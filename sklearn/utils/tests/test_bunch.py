import warnings

import numpy as np
import pytest

from sklearn.utils import Bunch


def test_bunch_attribute_deprecation():
    """Check that bunch raises deprecation message with `__getattr__`."""
    bunch = Bunch()
    values = np.asarray([1, 2, 3])
    msg = (
        "Key: 'values', is deprecated in 1.3 and will be "
        "removed in 1.5. Please use 'grid_values' instead"
    )
    bunch._set_deprecated(
        values, new_key="grid_values", deprecated_key="values", warning_message=msg
    )

    with warnings.catch_warnings():
        # Does not warn for "grid_values"
        warnings.simplefilter("error")
        v = bunch["grid_values"]

    assert v is values

    with pytest.warns(FutureWarning, match=msg):
        # Warns for "values"
        v = bunch["values"]

    assert v is values


def test_bunch_copy():
    """Check that `Bunch.copy` returns a `Bunch` with shallow-copied contents."""
    # Non-regression test for https://github.com/scikit-learn/scikit-learn/issues/27930
    data = [1, 2, 3]
    bunch = Bunch(message="hello", data=data)
    bunch[1] = "one"

    msg = "Key: 'values', is deprecated"
    bunch._set_deprecated(
        data, new_key="grid_values", deprecated_key="values", warning_message=msg
    )

    bunch_copy = bunch.copy()

    assert isinstance(bunch_copy, Bunch)
    assert bunch_copy is not bunch
    assert bunch_copy.message == "hello"
    assert bunch_copy[1] == "one"
    assert bunch_copy.data is data

    bunch_copy.extra = "only_in_copy"
    assert "extra" not in bunch

    with pytest.warns(FutureWarning, match=msg):
        assert bunch_copy["values"] is data

    bunch_copy._set_deprecated(
        [4], new_key="other_new", deprecated_key="other_old", warning_message="other"
    )
    assert "other_old" not in bunch.__dict__["_deprecated_key_to_warnings"]
