# BaseForest inheritance

```mermaid
classDiagram
    BaseForest <|-- ForestClassifier
    BaseForest <|-- ForestRegressor
    BaseForest <|-- RandomTreesEmbedding

    ForestClassifier <|-- RandomForestClassifier
    ForestClassifier <|-- ExtraTreesClassifier

    ForestRegressor <|-- RandomForestRegressor
    ForestRegressor <|-- ExtraTreesRegressor
```

Only the inheritance paths from `BaseForest` are shown; other mixins and base
classes are omitted. Class definitions are in `sklearn/ensemble/_forest.py`.
