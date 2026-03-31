# Definiteness

This is a custom Julia package developed for the **BI-JUL** course at FIT CTU.

The `Definiteness.jl` package provides functionality for determining the definiteness of square symmetric matrices.

| **Build Status** | **Documentation** |
|:----------------:|:-----------------:|
| [![pipeline status](https://gitlab.fit.cvut.cz/BI-JUL/B251/sobotma8/badges/solution/03-definiteness/pipeline.svg)](https://gitlab.fit.cvut.cz/BI-JUL/B251/sobotma8/-/pipelines) | [![docs](https://img.shields.io/badge/docs-latest-blue.svg)](https://bi-jul.pages.fit/Definiteness.jl/) |

## Features

* **Exact Arithmetic**: Automatically converts `Integer` to `Rational` for precision.
* **Floating Point**: Uses required tolerances for robust zero-comparison.
  $$\left(atol = \sqrt{\varepsilon(T)}\right)$$
* **Comprehensive Checks**: Implementation of `isPD`, `isPSD`, `isND`, `isNSD`, and `isID`.
* **Validation**: Strict `ArgumentError` handling for non-square or non-symmetric inputs.

## Quick Start

```julia
# To install:
# (@v1.12) pkg> add "git@gitlab.fit.cvut.cz:BI-JUL/B251/sobotma8"#solution/03-definiteness

using Definiteness

A = [4 2; 2 3]
isPD(A) # true
