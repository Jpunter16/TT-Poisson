# TT-Poisson
Implement Tensor-Train Decomposition to approximate the solution to Poisson's equation in high dimension.

# Package requirements
It requires two MATLAB packages, the first one is [TT-Toolbox](https://github.com/oseledets/TT-Toolbox), which implements the basic tools to work with Tensor-Train decomposition of tensors, and [TT-HJB](https://github.com/dolgov/TT-HJB), which implements a couple of functions that are used for the spectral discretisation of the problem. Those packages are expected to be in the same folder as this repository, as seen in the `setup.m` file.
