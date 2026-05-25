# Glymphatics-Simulation-Pipeline

## Project TODOs

- [x] **Set up GitHub project**
  - Create or use a single GitHub repository for the full glymphatics simulation pipeline.

- [ ] **Image module**
  - Extend the existing MRI-to-CT converter to also accept raw CT input.
  - Output:
    - Clean image array
    - Brain mask
    - Affine transform

- [ ] **Transducer placement UI**
  - Build a simple viewer where the user can click 4 skull-surface locations.
  - Export:
    - Transducer coordinates
    - Transducer orientations

- [x] **Offset generator**
  - Adapt the existing training-pipeline offset logic.
  - Sweep positional errors around each of the 4 ideal transducer positions:
    - X translation
    - Y translation
    - Z translation
    - Roll
    - Pitch
    - Yaw

- [x] **Simulation runner**
  - Wrap k-Wave simulation calls.
  - Fire transducers in two groups:
    - Left pair: L-anterior + L-posterior
    - Right pair: R-anterior + R-posterior
  - Run all offset simulation jobs.
  - Store simulation results.

- [x] **Analysis**
  - Apply the brain mask to each pressure field.
  - Compute:
    - Mean PNP
    - Peak PNP
    - Percent brain volume above a pressure threshold
  - Aggregate results into a summary table.
  - Generate at least one visualization.

- [ ] **Integration test**
  - Run one full pipeline from image input to simulation results output.
  - Confirm the full run completes without crashes.

- [ ] **README, test data, and scripts**
  - Create README documentation.
  - Add test data or sample inputs.
  - Add scripts for running the pipeline.
