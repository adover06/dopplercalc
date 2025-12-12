# Dopplercalc

A small application for computing Doppler shifts for the ISS (Ameture Radio).

## Features
- Compute observed frequency or source velocity from inputs
- Classical (non-relativistic) and relativistic options
- Accepts velocities in m/s, km/s, and fractions of c
- Small, test-covered core and simple CLI

## Installation

Clone repo:
```
git clone https://github.com/adover06/dopplercalc
cd dopplercalc
```
Create Virtual Enviroment (optional)
Install dependencies:
```
pip install -r requirements.txt
```

## Quick CLI Usage
```
# compute observed frequency (classical, source approaching observer)
dopplercalc --frequency 440 --velocity -30 --medium-speed 343

# compute velocity given emitted and observed frequencies (relativistic)
dopplercalc --emitted 5e14 --observed 5.01e14 --relativistic
```

Adjust function and module names to match your implementation.

## Formulas
- Classical (stationary observer, moving source): f' = f * (v / (v - v_s))
- Relativistic (longitudinal): f' = f * sqrt((1 + β) / (1 - β)), where β = v/c

Document any sign conventions and frame assumptions used in your code.
