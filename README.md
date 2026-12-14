# cdk2-qsar-sumayya-akram

This project was developed during the computer-aided drug design bootcamp run by The Insilico Lab.
It uses molecular structures to predict the pIC50 values of human CDK2 inhibitors.

Author: Sumayya Akram

## The data

Human CDK2 (CHEMBL301) biochemical IC50 records from ChEMBL; exact IC50 measurements in nM with available pChEMBL values and SMILES. Repeated canonical SMILES aggregated by median pIC50.

After removing rows with missing values and structures that RDKit could not process, 2035 compounds remained.
These compounds contain 898 distinct Murcko scaffolds.
The average molecular weight is 420.5 Da.
78.7 per cent of the compounds satisfy all four Lipinski criteria.
This indicates that most compounds satisfy basic physicochemical criteria, but Lipinski compliance alone does not establish drug-likeness or biological suitability.

Source: https://www.ebi.ac.uk/chembl/explore/target/CHEMBL301

## How I built the model

Each molecule is represented by a Morgan fingerprint with radius 2 and 2048 bits.
Fingerprints were calculated using RDKit version 2026.09.3.
The prediction algorithm is a RandomForestRegressor containing 150 trees, with a minimum of two samples per leaf.
The model was implemented using scikit-learn version 1.6.1.
The random seed was 42. The fixed seed supports reproducibility when the dataset and software environment remain unchanged.

Model performance was evaluated using two validation strategies. The random split held out 20 per cent of compounds, whereas the scaffold split held out entire chemical scaffolds.
The scaffold split provides a more demanding assessment of generalisation to previously unseen chemical scaffolds.

## Results

| Validation method | R2 | RMSE (pIC50 log units) | MAE (pIC50 log units) |
|---|---:|---:|---:|
| Random split | 0.584 | 0.73 | 0.553 |
| Scaffold split | 0.372 | 0.971 | Not reported |

The scaffold-split R2 is the more relevant measure when estimating the model's ability to predict compounds containing chemical scaffolds not represented in the training set.
The difference between random-split and scaffold-split performance indicates reduced predictive performance for unseen scaffolds.

A Y-scrambling test was also performed by randomly shuffling the activity labels and retraining the model.
The resulting R2 was -0.21. Its negative value is consistent with the absence of useful predictive signal in the shuffled labels.

![Model performance](figures/figure_2_model_performance.png)

## Applicability domain

The applicability domain was investigated using the maximum Tanimoto similarity between each scaffold-split test compound and the training compounds.
The mean nearest-neighbour similarity was 0.577.
The mean prediction errors across the similarity bands, from lowest to highest similarity, were 1.07, 0.8, 0.6 pIC50 log units, respectively.

Predictions for molecules with low similarity to the training compounds should be interpreted cautiously because their reliability may be reduced.
Tanimoto similarity should therefore be considered alongside each model prediction.

![Applicability domain](figures/figure_3_applicability_domain.png)

## What I found

The aim of this project was to create a machine-learning QSAR model which can predict the pIC50 of all 
CDK2 inhibitors by molecular structure. Morgan fingerprints were used for representing their molecular 
structures and a Random Forest regression algorithm was used. The model obtained an R^2 of 0.584 
with a random split and 0.372 with a scaffold split. These values indicate that the model is not as effective at predicting compounds with chemical scaffolds not included in the
training set. The more meaningful measure of generalisation for medicinal chemistry applications is thus 
the scaffold-split R² in the case of structurally novel compounds. But the model has its drawbacks, such 
as the fact that experimental activity data is not available for all compounds and that the accuracy of 
the model has limits for structurally dissimilar compounds and uncertainty when outside the applicability 
domain. Predicted pIC50s are not experimentally confirmed potency measurements.

## Limitations

The activity measurements originate from experimental records in ChEMBL. Differences in assay conditions, protocols and laboratories may introduce variability into the activity data.
The model predicts CDK2-associated pIC50 values but does not predict toxicity, selectivity, solubility, pharmacokinetics or synthetic feasibility.
Its predictions may also be less reliable for compounds outside the chemical space represented in the training dataset.
The model inherits potential biases and limitations present in the underlying experimental dataset.

## What is in this repository

```text
README.md                      Project documentation
notebook.ipynb                 Executable project notebook
data/clean_dataset.csv         Cleaned molecular dataset
figures/                       Generated figures
model/random_forest.joblib     Trained Random Forest model
model/metrics.json             Model performance metrics
requirements.txt               Required Python packages
CITATION.cff                   Citation information
.zenodo.json                   Zenodo metadata
LICENSE                        MIT licence
```

## Running the project again

Open notebook.ipynb in Google Colab and execute the cells in their specified order.
The notebook retrieves the CDK2 activity records from ChEMBL through its data source. Reproducing the exact results requires the same dataset version, processing steps, random seed and software environment.

## Using the saved model

```python
import joblib
from rdkit import Chem
from rdkit.Chem import AllChem

model = joblib.load('model/random_forest.joblib')

generator = AllChem.GetMorganGenerator(radius=2, fpSize=2048)

molecule = Chem.MolFromSmiles('CC(=O)Oc1ccccc1C(=O)O')

fingerprint = generator.GetFingerprintAsNumPy(molecule).reshape(1, -1)

print(model.predict(fingerprint))
```

## Citation and licence

Citation information is provided in CITATION.cff. The project code is released under the MIT licence. The original data remain subject to their source licence.
