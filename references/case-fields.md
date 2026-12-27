# Field dictionaries (mapping aids)

These describe the three fixed datasets the platform uses. Use them to interpret
columns **only after** reading the actual file headers: the actual column names,
order, and units in the provided file always take precedence. If the actual file
differs from what is written here, follow the file and note the difference.

## UCI Concrete Compressive Strength (1030 rows)

| canonical name | meaning | unit | role |
|---|---|---|---|
| cement | Portland cement content | kg/m^3 | predictor |
| blast_furnace_slag | blast-furnace slag content | kg/m^3 | predictor |
| fly_ash | fly ash content | kg/m^3 | predictor |
| water | water content | kg/m^3 | predictor |
| superplasticizer | superplasticizer content | kg/m^3 | predictor |
| coarse_aggregate | coarse aggregate content | kg/m^3 | predictor |
| fine_aggregate | fine aggregate content | kg/m^3 | predictor |
| age | age at testing | days (1–365) | predictor |
| strength | concrete compressive strength | MPa | target |

Notes: 1030 rows, no missing values in the canonical snapshot. This is a
regression table (continuous predictors, continuous response); group comparison
is normally not applicable. A linear model on raw features typically explains
about 60% of variance (R^2 ~ 0.6); non-linear models do better.

## UCI Iris (150 rows, Bezdek source variant)

| canonical name | meaning | unit | role |
|---|---|---|---|
| sepal_length | sepal length | cm | feature |
| sepal_width | sepal width | cm | feature |
| petal_length | petal length | cm | feature |
| petal_width | petal width | cm | feature |
| species / class | Iris-setosa / Iris-versicolor / Iris-virginica | — | group (3 levels) |

Notes: 150 rows, one known exact-duplicate row (150 -> 149 unique). Each class
has 50 rows before deduplication. Species is the natural grouping for group
comparisons (ANOVA / Kruskal-Wallis per feature).

## UCI Wine (178 rows)

| canonical name | meaning | unit | role |
|---|---|---|---|
| class | cultivar code 1 / 2 / 3 | — | group (3 levels) |
| alcohol | alcohol content | % | feature |
| malic_acid | malic acid | g/l | feature |
| ash | ash | g/l | feature |
| alcalinity_of_ash | alcalinity of ash | — | feature |
| magnesium | magnesium | mg/l | feature |
| total_phenols | total phenols | — | feature |
| flavanoids | flavanoids | — | feature |
| nonflavanoid_phenols | nonflavanoid phenols | — | feature |
| proanthocyanins | proanthocyanins | — | feature |
| color_intensity | color intensity | — | feature |
| hue | hue | — | feature |
| od280_od315 | OD280/OD315 of diluted wines | — | feature |
| proline | proline | mg/l | feature |

Notes: 178 rows, no missing values. `class` (1/2/3) is the grouping for
cultivar comparisons; all 13 features are continuous.
