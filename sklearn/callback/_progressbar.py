# Authors: The scikit-learn developers
# SPDX-License-Identifier: BSD-3-Clause

from datetime import timedelta
from numbers import Integral
from queue import Queue
from threading import Thread

from sklearn.callback._base import AutoPropagatedCallbackMixin, FitCallback
from sklearn.callback._callback_context import get_context_path
from sklearn.callback._transport import Channel
from sklearn.utils._optional_dependencies import check_rich_support
from sklearn.utils._param_validation import Interval, validate_params

# Per-fit local queues, monitors, and renderers, keyed by the run's `root_uuid`. These
# are not picklable so they live here rather than on the callback instance. Entries are
# added in `setup` and removed in `teardown`.
_run_queues = {}
_run_monitors = {}
_run_renderers = {}


class ProgressBar(AutoPropagatedCallbackMixin, FitCallback):
    """Callback that displays progress bars for each iterative step of an estimator.

    Parameters
    ----------
    max_propagation_depth : int, default=1
        The maximum depth of nested levels of estimators to display progress bars for.
        0 means that the progress of only the outermost estimator is displayed.
        If set to None, all levels are displayed.

    Notes
    -----
    This callback requires rich to be installed.
    """

    @validate_params(
        {"max_propagation_depth": [Interval(Integral, 0, None, closed="left"), None]},
        prefer_skip_nested_validation=True,
    )
    def __init__(self, max_propagation_depth=1):
        check_rich_support("Progressbar")

        self.max_propagation_depth = max_propagation_depth
        self._disabled_runs = set()

        # Per-fit channels, keyed by `root_uuid`.
        self._channels = {}

    def setup(self, estimator, context):
        # Disable for current fit run if another ProgressBar is attached, except for the
        # last one in the callback list.
        id_in_cb_list = estimator._skl_callbacks.index(self)
        for cb in estimator._skl_callbacks[id_in_cb_list + 1 :]:
            if isinstance(cb, (ProgressBar, ProgressBarMonoThread)) and cb is not self:
                # This callback is not the last `ProgressBar` instance in the
                # list of registered callbacks for this estimator, therefore,
                # it disables its own execution in the context of the current
                # run.
                # Note that the same instance could be also used elsewhere in
                # different contexts, so the disabling mechanism is scoped by
                # by the active context.
                self._disabled_runs.add(context.root_uuid)
                return

        # Lazily create the per-fit transport state. `setup` runs on the main
        # process for the common case where `ProgressBar` is registered on (or
        # auto-propagated from) the outermost estimator. In the degraded case
        # where the outer function does not support callbacks, this may run
        # inside a worker process; that worker will then open its own channel
        # and the events will be process-local — the callback runs in slightly
        # degraded mode but does not crash.
        queue = Queue()
        # `queue.put` is the message consumer that the channel will use to forward
        # information to the rich monitor thread.
        self._channels[context.root_uuid] = Channel(message_consumer=queue.put)

        progress_monitor = RichProgressMonitor(queue=queue)
        progress_monitor.start()

        _run_queues[context.root_uuid] = queue
        _run_monitors[context.root_uuid] = progress_monitor

    def on_fit_task_begin(self, estimator, context):
        """Method called at the beginning of each fit task of the estimator.

        Parameters
        ----------
        estimator : estimator instance
            The estimator calling this callback hook.

        context : `sklearn.callback.CallbackContext` instance
            Context of the corresponding task.
        """
        # A new progress bar is created at the beginning of each task that is not a
        # leaf, except if it's also the root task of an estimator.
        if context.root_uuid not in self._disabled_runs and (
            context.max_subtasks != 0
            or context.parent is None
            or context.source_estimator_name is not None
        ):
            # We pass the minimal information to the queue that is necessary to create a
            # progress bar and not the context to avoid pickling the context and its
            # ancestors.
            path = [ctx.task_id for ctx in get_context_path(context)]
            self._channels[context.root_uuid].send(
                {
                    "event": "begin",
                    "path": path,
                    "task_name": context.task_name,
                    "task_id": context.task_id,
                    "max_subtasks": context.max_subtasks,
                    "estimator_name": context.estimator_name,
                    "source_estimator_name": context.source_estimator_name,
                    "source_task_name": context.source_task_name,
                },
            )

    def on_fit_task_end(self, estimator, context):
        """Method called at the end of each fit task of the estimator.

        Parameters
        ----------
        estimator : estimator instance
            The estimator calling this callback hook.

        context : `sklearn.callback.CallbackContext` instance
            Context of the corresponding task.
        """
        # The path is enough to update the progress of the task and its ancestors.
        if context.root_uuid in self._disabled_runs:
            return

        self._channels[context.root_uuid].send(
            {
                "event": "end",
                "path": [ctx.task_id for ctx in get_context_path(context)],
            },
        )

    def teardown(self, estimator, context):
        if context.root_uuid in self._disabled_runs:
            self._disabled_runs.remove(context.root_uuid)
        else:
            # Fit is finished. Signal that the queue won't receive any more tasks, close
            # the monitor thread and the channel.
            _run_queues.pop(context.root_uuid).put(None)
            _run_monitors.pop(context.root_uuid).join()
            self._channels.pop(context.root_uuid).close()


class ProgressBarMonoThread(AutoPropagatedCallbackMixin, FitCallback):
    """Single-threaded callback that displays progress bars for each iterative step.

    Functionally equivalent to :class:`ProgressBar` for single-process execution,
    without spawning any background threads.

    Parameters
    ----------
    max_propagation_depth : int, default=1
        The maximum depth of nested levels of estimators to display progress bars for.
        0 means that the progress of only the outermost estimator is displayed.
        If set to None, all levels are displayed.

    Notes
    -----
    This callback requires rich to be installed.
    """

    @validate_params(
        {"max_propagation_depth": [Interval(Integral, 0, None, closed="left"), None]},
        prefer_skip_nested_validation=True,
    )
    def __init__(self, max_propagation_depth=1):
        check_rich_support("ProgressBarMonoThread")

        self.max_propagation_depth = max_propagation_depth
        self._disabled_runs = set()

    def setup(self, estimator, context):
        id_in_cb_list = estimator._skl_callbacks.index(self)
        for cb in estimator._skl_callbacks[id_in_cb_list + 1 :]:
            if isinstance(cb, (ProgressBar, ProgressBarMonoThread)) and cb is not self:
                self._disabled_runs.add(context.root_uuid)
                return

        renderer = _RichProgressRenderer(auto_refresh=False)
        renderer.start()
        _run_renderers[context.root_uuid] = renderer

    def on_fit_task_begin(self, estimator, context):
        """Method called at the beginning of each fit task of the estimator.

        Parameters
        ----------
        estimator : estimator instance
            The estimator calling this callback hook.

        context : `sklearn.callback.CallbackContext` instance
            Context of the corresponding task.
        """
        if context.root_uuid not in self._disabled_runs and (
            context.max_subtasks != 0
            or context.parent is None
            or context.source_estimator_name is not None
        ):
            path = [ctx.task_id for ctx in get_context_path(context)]
            renderer = _run_renderers[context.root_uuid]
            renderer.on_task_begin(
                {
                    "path": path,
                    "task_name": context.task_name,
                    "task_id": context.task_id,
                    "max_subtasks": context.max_subtasks,
                    "estimator_name": context.estimator_name,
                    "source_estimator_name": context.source_estimator_name,
                    "source_task_name": context.source_task_name,
                }
            )
            renderer.refresh()

    def on_fit_task_end(self, estimator, context):
        """Method called at the end of each fit task of the estimator.

        Parameters
        ----------
        estimator : estimator instance
            The estimator calling this callback hook.

        context : `sklearn.callback.CallbackContext` instance
            Context of the corresponding task.
        """
        if context.root_uuid in self._disabled_runs:
            return

        renderer = _run_renderers[context.root_uuid]
        renderer.on_task_end(
            {
                "path": [ctx.task_id for ctx in get_context_path(context)],
            }
        )
        renderer.refresh()

    def teardown(self, estimator, context):
        if context.root_uuid in self._disabled_runs:
            self._disabled_runs.remove(context.root_uuid)
        else:
            renderer = _run_renderers.pop(context.root_uuid)
            renderer.refresh()
            renderer.stop()


try:
    from rich.console import Console
    from rich.progress import BarColumn, Progress, TextColumn, TimeRemainingColumn
    from rich.style import Style
    from rich.text import Text

    class _Progress(Progress):
        # Custom Progress class to allow showing the tasks in a given order (given by
        # setting the _ordered_tasks attribute). In particular it allows to dynamically
        # create and insert tasks between existing tasks.
        def get_renderables(self):
            yield self.make_tasks_table(getattr(self, "_ordered_tasks", []))

    class _StyledTimeRemainingColumn(TimeRemainingColumn):
        """Time column with millisecond precision and color styling."""

        def render(self, task):
            if self.elapsed_when_finished and task.finished:
                seconds = task.finished_time
            else:
                seconds = task.time_remaining

            if seconds is None:
                return Text("-:--:--.---")

            ms = round(seconds % 1 * 1000)
            text = Text(f"{timedelta(seconds=int(seconds))}.{ms:03d}")
            text.style = "#29ABE2" if task.finished else "#F7931E"
            return text

    class _StyledPercentageColumn(TextColumn):
        """Percentage column with color styling."""

        def render(self, task):
            text = super().render(task)
            text.style = "#29ABE2" if task.finished else "#F7931E"
            return text

except ImportError:
    pass


def _is_ipython_notebook():
    """Return True if running inside an IPython notebook (including JupyterLite)."""
    try:
        from IPython import get_ipython
    except ImportError:
        return False
    ipython = get_ipython()
    if ipython is None:
        return False
    return ipython.__class__.__name__ != "TerminalInteractiveShell"


class _RichProgressRenderer:
    """Synchronous rich progress renderer managing a tree of nested `RichTask`s.

    Parameters
    ----------
    auto_refresh : bool, default=True
        Whether `rich.progress.Progress` should spawn its background refresh thread.
        Set to `False` for strictly single-threaded usage.
    """

    def __init__(self, *, auto_refresh=True):
        # In a notebook, `rich.live.Live` (used by `rich.progress.Progress`) only
        # renders through `ipywidgets`, and `rich` does not detect JupyterLite as a
        # Jupyter environment, so `refresh()` is a no-op until the cell finishes and
        # the bar only shows its final state. To get intermediate updates without
        # `ipywidgets` or a background thread, we instead render the progress
        # renderable to HTML and push it to the notebook with IPython's
        # `display(..., display_id=True)` and `handle.update(...)`. This is only used
        # when `auto_refresh=False` (the single-threaded path) and inside an IPython
        # shell; otherwise we fall back to the regular `rich.progress.Progress` flow.
        self._use_ipython_display = not auto_refresh and _is_ipython_notebook()
        self._display_handle = None

        console = (
            Console(force_jupyter=False, color_system="truecolor")
            if self._use_ipython_display
            else None
        )
        self.progress_ctx = _Progress(
            TextColumn("[progress.description]{task.description}"),
            BarColumn(
                complete_style=Style(color="#F7931E"),
                finished_style=Style(color="#29ABE2"),
                pulse_style=Style(color="#F7931E"),
            ),
            _StyledPercentageColumn("{task.percentage:>3.0f}%"),
            _StyledTimeRemainingColumn(elapsed_when_finished=True),
            auto_refresh=auto_refresh,
            console=console,
        )
        # Holds the root of the tree of rich tasks (i.e. progress bars) that will be
        # created dynamically as the task tree of the estimator is traversed.
        self.root_rich_task = None

    def start(self):
        if not self._use_ipython_display:
            self.progress_ctx.start()

    def stop(self):
        if not self._use_ipython_display:
            self.progress_ctx.stop()

    def refresh(self):
        if self._use_ipython_display:
            from IPython.display import HTML, display
            from rich.jupyter import _render_segments

            segments = self.progress_ctx.console.render(
                self.progress_ctx.get_renderable()
            )
            html = HTML(_render_segments(segments))
            if self._display_handle is None:
                self._display_handle = display(html, display_id=True)
            else:
                self._display_handle.update(html)
        else:
            self.progress_ctx.refresh()

    def on_task_begin(self, task_info):
        """Create a progress bar for the task and update the list of ordered tasks."""
        path = task_info.pop("path")

        rich_task = RichTask(
            progress_ctx=self.progress_ctx, task_info=task_info, depth=len(path) - 1
        )
        if rich_task.depth == 0:
            self.root_rich_task = rich_task
        else:
            parent = self.root_rich_task.get_descendants(path)[-2]
            parent.children[path[-1]] = rich_task

        self.progress_ctx._ordered_tasks = [
            self.progress_ctx.tasks[task.id] for task in self.root_rich_task
        ]

    def on_task_end(self, task_info):
        """Update the progress of the task and its ancestors recursively."""
        path = task_info.pop("path")
        *ancestors, task = self.root_rich_task.get_descendants(path)

        if task is None:
            # a leaf task of the estimator, no progress bar was created for it
            task = RichTask(self.progress_ctx, task_info, depth=len(ancestors))
            ancestors[-1].children[path[-1]] = task
        else:
            # Task is finished. Render the progress bar as 100% completed regardless of
            # its progress because a task may execute less tasks than its max_subtasks.
            task.completed = task.total
            self.progress_ctx.update(task.id, completed=1, total=1)

        for ancestor in reversed(ancestors):
            if ancestor.total is None:
                continue

            completed = ancestor.progress * ancestor.total
            self.progress_ctx.update(ancestor.id, completed=completed)


class RichProgressMonitor(Thread):
    """Thread monitoring the progress of an estimator with rich based display.

    The display is a list of nested rich tasks using `rich.Progress`. There is one for
    each non-leaf node in the task tree of the estimator.

    Parameters
    ----------
    queue : `queue.Queue` instance
        This thread will run until the queue is empty.
    """

    def __init__(self, *, queue):
        super().__init__()
        self.queue = queue

    @property
    def root_rich_task(self):
        return self._renderer.root_rich_task

    def run(self):
        self._renderer = _RichProgressRenderer(auto_refresh=True)
        self.progress_ctx = self._renderer.progress_ctx

        with self.progress_ctx:
            while task_info := self.queue.get():
                if task_info.pop("event") == "begin":
                    self._on_task_begin(task_info)
                else:
                    self._on_task_end(task_info)

            self._renderer.refresh()

    def _on_task_begin(self, task_info):
        """Create a progress bar for the task and update the list of ordered tasks."""
        self._renderer.on_task_begin(task_info)

    def _on_task_end(self, task_info):
        """Update the progress of the task and its ancestors recursively."""
        self._renderer.on_task_end(task_info)


class RichTask:
    """A task, i.e. progressbar, in the tree of rich tasks.

    There is a rich task for each non-leaf task in the context tree of the estimator.

    Parameters
    ----------
    progress_ctx : `rich.Progress` instance
        The progress context to which this task belongs.

    task_info : dict
        Information about the task for which this rich task is created.

    depth : int
        The depth of the task in the tree of rich tasks.

    Attributes
    ----------
    completed : int
        The number of completed subtasks.

    total : int or None
        The total number of subtasks. None if the total number of subtasks is not known.

    progress : float
        The fraction, between 0 and 1, of the task that is completed.

    id : int
        The ID of the task in the Progress context.

    children : dict
        A mapping from the index of a child to the child node `{idx: RichTask}`.
        For a leaf, it's an empty dictionary.
    """

    def __init__(self, progress_ctx, task_info, *, depth):
        self.children = {}
        self.depth = depth
        self.completed = 0
        self.total = task_info.pop("max_subtasks", 0)

        if task_info:
            description = self._format_task_description(task_info)
            self.id = progress_ctx.add_task(description, total=self.total)

    @property
    def progress(self):
        """Return the fraction of the task that is completed."""
        if self.completed == self.total:
            return 1.0
        if self.total is None:
            return 0.0
        return sum(child.progress for child in self.children.values()) / self.total

    def _format_task_description(self, task_info):
        """Return a formatted description for the task."""
        indent = f"{'  ' * self.depth}"
        task_desc = f"{task_info['estimator_name']} - {task_info['task_name']}"
        id_mark = f" #{task_info['task_id']}" if self.depth > 0 else ""
        source_task_desc = (
            f"{task_info['source_estimator_name']} - {task_info['source_task_name']} | "
            if task_info["source_estimator_name"] is not None
            else ""
        )
        return f"{indent}{source_task_desc}{task_desc}{id_mark}"

    def get_descendants(self, path):
        """Return the descendants from this task along the given path."""
        if len(path) == 1:
            return [self]
        if path[1] not in self.children:
            return [self, None]
        return [self] + self.children[path[1]].get_descendants(path[1:])

    def __iter__(self):
        """Pre-order depth-first traversal, only including tasks with a progress bar."""
        if hasattr(self, "id"):
            yield self
            for child in self.children.values():
                yield from child
