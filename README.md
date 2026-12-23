# TT-Poisson
Implement Tensor-Train Decomposition to approximate the solution to Poisson's equation in high dimension. `poisson_TT_decomp.m` is the function which implements the function that gives the approximation to the solution of Poisson's equation. `Poisson_Convergence.m` shows the convergence of this algorithm as both the dimension, the number of polynomials used and the tolerance changes.

# Package requirements
It requires two MATLAB packages, the first one is [TT-Toolbox](https://github.com/oseledets/TT-Toolbox), which implements the basic tools to work with Tensor-Train decomposition of tensors, and [TT-HJB](https://github.com/dolgov/TT-HJB), which implements a couple of functions that are used for the spectral discretisation of the problem. Those packages are expected to be in the same folder as this repository, as seen in the `setup.m` file.
