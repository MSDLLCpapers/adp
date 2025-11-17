# Quick Start Guide

## Installation

```bash
pip install -e .
```

## Basic Usage

### 1. Python API - Simple Example

```python
from adp import DosePredictor

predictor = DosePredictor(
    animal="RAT",
    pk_model="one_comp",
    parent_weight=450.5,
    bioavailability=0.85,
    absorption_rate_constant=0.5,
    human_fraction_unbound=0.1,
    animal_fraction_unbound=0.15,
    target_concentration=1.0,
    in_vitro_potency_uM=0.05,
    pk_target="Ctrough",
    tau=24.0,
    time_t=24.0,
    is_single_dose=False,
    animal_v1_L_per_kg=2.5,
    animal_cl_L_per_hr_per_kg=0.8
)

predictor.predict()

print(f"Target Dose: {predictor.target_dose_mg:.2f} mg")
print(f"Half-life: {predictor.half_life:.2f} hr")
print(f"Cmax: {predictor.max_concentration:.4f} μM")
```

### 2. Command-Line - Single Prediction

```bash
adp --animal RAT --pk-model one_comp --parent-weight 450.5 \
    --bioavailability 0.85 --absorption-rate-constant 0.5 \
    --human-fraction-unbound 0.1 --animal-fraction-unbound 0.15 \
    --target-concentration 1.0 --in-vitro-potency-uM 0.05 \
    --pk-target Ctrough --tau 24.0 --time-t 24.0 \
    --animal-v1-L-per-kg 2.5 --animal-cl-L-per-hr-per-kg 0.8
```

### 3. Command-Line - Batch from JSON

Create a JSON file with a list of parameter sets (e.g., `compounds.json`):
```json
[
  {
    "animal": "RAT",
    "pk_model": "one_comp",
    "parent_weight": 450.5,
    "bioavailability": 0.85,
    "absorption_rate_constant": 0.5,
    "human_fraction_unbound": 0.1,
    "animal_fraction_unbound": 0.15,
    "target_concentration": 1.0,
    "in_vitro_potency_uM": 0.05,
    "pk_target": "Ctrough",
    "tau": 24.0,
    "time_t": 24.0,
    "is_single_dose": false,
    "animal_v1_L_per_kg": 2.5,
    "animal_cl_L_per_hr_per_kg": 0.8
  }
]
```

Run batch prediction:
```bash
adp --input-json examples/example_input.json --output-json results.json
```

### 4. Command-Line - Batch from CSV

Create a CSV file with parameter columns (e.g., `compounds.csv`):
```csv
animal,pk_model,parent_weight,bioavailability,absorption_rate_constant,human_fraction_unbound,animal_fraction_unbound,target_concentration,in_vitro_potency_uM,pk_target,tau,time_t,is_single_dose,animal_v1_L_per_kg,animal_cl_L_per_hr_per_kg
RAT,one_comp,450.5,0.85,0.5,0.1,0.15,1.0,0.05,Ctrough,24.0,24.0,False,2.5,0.8
DOG,two_comp,550.8,0.75,0.8,0.08,0.12,2.5,0.1,Cssavg,12.0,12.0,False,1.8,0.5
```

Run batch prediction:
```bash
adp --input-csv examples/example_input.csv --output-csv results.csv
```

## Common Scenarios

### One-Compartment Model (Rat → Human)
```python
from adp import DosePredictor

predictor = DosePredictor(
    animal="RAT",
    pk_model="one_comp",
    parent_weight=450.5,
    bioavailability=0.85,
    absorption_rate_constant=0.5,
    human_fraction_unbound=0.1,
    animal_fraction_unbound=0.15,
    target_concentration=1.0,
    in_vitro_potency_uM=0.05,
    pk_target="Ctrough",
    tau=24.0,
    time_t=24.0,
    is_single_dose=False,
    animal_v1_L_per_kg=2.5,
    animal_cl_L_per_hr_per_kg=0.8
)
predictor.predict()
```

### Two-Compartment Model (Dog → Human)
```python
predictor = DosePredictor(
    animal="DOG",
    pk_model="two_comp",
    parent_weight=550.8,
    bioavailability=0.75,
    absorption_rate_constant=0.8,
    human_fraction_unbound=0.08,
    animal_fraction_unbound=0.12,
    target_concentration=2.5,
    in_vitro_potency_uM=0.1,
    pk_target="Cssavg",
    tau=12.0,
    time_t=12.0,
    is_single_dose=False,
    animal_v1_L_per_kg=1.8,
    animal_v2_L_per_kg=1.2,
    animal_cl_L_per_hr_per_kg=0.5,
    animal_cl2_L_per_hr_per_kg=0.3
)
predictor.predict()
```

### Single Dose Prediction
```python
predictor = DosePredictor(
    animal="MONKEY",
    pk_model="one_comp",
    parent_weight=400.0,
    bioavailability=0.9,
    absorption_rate_constant=0.6,
    human_fraction_unbound=0.15,
    animal_fraction_unbound=0.2,
    target_concentration=0.5,
    in_vitro_potency_uM=0.02,
    pk_target="Cssavg",
    tau=24.0,
    time_t=4.0,
    is_single_dose=True,  # Single dose
    animal_v1_L_per_kg=2.0,
    animal_cl_L_per_hr_per_kg=0.6
)
predictor.predict()
# Access AUC to infinity
print(f"AUC(0-∞): {predictor.auc_infinity:.2f} μM·hr")
```

### Using Human PK Directly (No Scaling)
```python
predictor = DosePredictor(
    animal="RAT",  # Required but not used for scaling
    pk_model="one_comp",
    parent_weight=400.0,
    bioavailability=0.9,
    absorption_rate_constant=0.6,
    human_fraction_unbound=0.15,
    animal_fraction_unbound=0.2,  # Not used if human params provided
    target_concentration=0.5,
    in_vitro_potency_uM=0.02,
    pk_target="Cssavg",
    tau=24.0,
    time_t=4.0,
    is_single_dose=True,
    # Provide human parameters directly
    human_v1_L_per_kg=1.5,
    human_cl_L_per_hr_per_kg=0.4
)
predictor.predict()
```

## Output Interpretation

Key attributes after calling `predict()`:

| Attribute | Description | Units |
|-----------|-------------|-------|
| `target_dose_mg` | **Predicted dose** | mg |
| `half_life` | Elimination half-life | hr |
| `time_to_max_concentration` | Time to reach Cmax | hr |
| `max_concentration` | Maximum concentration | μM |
| `auc_tau` | AUC over dosing interval | μM·hr |
| `auc_infinity` | AUC to infinity (single dose) | μM·hr |
| `volume_ligand_efficiency` | VLE metric | - |
| `execution_comments` | Warnings/errors | list |

## Documentation

See `README.md` for complete parameter descriptions and detailed documentation.
