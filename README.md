# final_project_TEM
# TEM Project – Magnetic Monopoles

This project contains two Python simulations that study the interaction between an electric charge and a magnetic monopole. The main objective is to compare the numerical results with the analytical predictions.

## Part A – Charge Motion in a Magnetic Monopole Field

**File:** `part_a_tem_project.py`

This code simulates the motion of an electric charge in the magnetic field produced by a stationary magnetic monopole.

### How it works

- Defines the initial position, velocity and simulation parameters.
- The `equations()` function defines the equations of motion using the magnetic Lorentz force.
- Uses `solve_ivp()` with the DOP853 integration method to calculate the position and velocity of the particle over time.
- Calculates the mechanical and total angular momentum.
- Constructs the analytically predicted Poincaré cone and compares it with the numerical trajectory.
- Checks the conservation of speed and total angular momentum.
- Repeats the simulation for different relative tolerances to evaluate numerical accuracy.

### Outputs

- 3D visualization of the particle trajectory and the predicted Poincaré cone.
- Maximum cone deviation and conservation errors.
- Log-log plot of conservation errors versus integrator tolerance.

## Part B – Electromagnetic Field Angular Momentum

**File:** `part_b_tem_project.py`

This code calculates the electromagnetic field angular momentum of a stationary electric charge and a magnetic monopole separated by a distance `d`.

### How it works

- `create_grid()` creates a numerical integration grid in cylindrical coordinates using the midpoint method.
- `integrand()` defines the normalized angular momentum integrand.
- `compute_Lz()` calculates the z-component of the field angular momentum using numerical integration.
- `compute_L_vector()` calculates all three components of the field angular momentum, including the azimuthal integration.

The code also performs three numerical tests:

- **Separation test:** studies whether the field angular momentum depends on the distance between the charge and the monopole.
- **Grid resolution test:** evaluates how the numerical error changes when the number of grid points increases.
- **Integration cutoff test:** evaluates how the numerical error changes when the integration domain becomes larger.

### Outputs

- Numerical and analytical angular momentum values.
- Absolute and percentage errors.
- Tables containing the numerical results.
- Field angular momentum versus separation plot.
- Grid resolution convergence plot.
- Integration cutoff convergence plot.

## Requirements

- Python 3
- NumPy
- SciPy
- Matplotlib
- Pandas

## How to run

Both codes were developed in Google Colab. Open the corresponding file and run the code in order.

The main simulation parameters can be modified at the beginning of each script.

Before running the codes, make sure Google Drive is mounted and the output directory exists, or modify the paths in `plt.savefig()` to save the figures in a different location.
