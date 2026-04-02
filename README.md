# Multilayer Optical Reflectance Simulation (C)

## Overview

This project models the **optical reflectance of dielectric multilayer structures** using numerical methods implemented in C.

The simulation computes how light interacts with layered media by applying **matrix-based methods and complex arithmetic**, allowing reflectance to be evaluated across a range of wavelengths.

The project demonstrates how computational techniques can be used to analyse physical systems involving **wave propagation and interference**.

---

## Key Features

* Simulation of optical reflectance in:

  * Single-layer systems
  * Bilayer structures
  * Multi-layer stacks with arbitrary depth
* Wavelength-dependent analysis (300nm – 800nm)
* Use of **matrix multiplication** to model layer interactions
* Implementation of **complex number operations**
* Generation of data for plotting reflectance spectra

---

## Technical Concepts

* Matrix methods for wave propagation
* Complex arithmetic in C
* Numerical simulation over parameter ranges
* Structured programming and modular design
* Multi-variable system modelling

---

## Project Structure

```id="lgx8vt"
singlay.c     # Single-layer reflectance calculation
doublay.c     # Bilayer system simulation
multilay.c    # Multi-layer reflectance for arbitrary stacks
clib.c        # Complex number and matrix operations
clib.h        # Header file for complex library
spectrum.dat  # Output data for reflectance vs wavelength
```

---

## How It Works

* Each dielectric layer is represented by a **2×2 matrix**
* Matrices are multiplied to model propagation through multiple layers
* Complex arithmetic is used to compute reflectivity
* Reflectance is calculated as the squared magnitude of the reflection coefficient
* Simulations are run across a wavelength range to generate spectra

---

## Computational Methods Used

* C (core implementation)
* Custom complex number library
* Matrix operations
* Basic data output for visualisation (e.g. Excel/plotting tools)

---

## Example Output

*  Use the generated `spectrum.dat` file to plot reflectance vs wavelength
* Comparison of reflectance for different numbers of layers
* Increasing reflectance with additional bilayers (high-reflectivity regions)

---

## Why This Project Matters

This project demonstrates the ability to:

* Implement **numerical simulations in a low-level language (C)**
* Work with **mathematical models and matrix-based systems**
* Handle **complex data types and operations**
* Structure programs for **scalability and reuse**
* Translate theoretical models into working computational solutions

---

## Author

[Amisha B-D]
