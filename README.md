# randomly-oriented-divisor-graphs

This repository contains the source codes and data used for the simulations, regressions, and plots for the paper **[On the Largest Strongly Connected Component of Randomly Oriented Divisor Graphs](LINK TO PAPER TO BE FILLED IN LATER)**, by [Jihyung Kim](https://github.com/LoveLow-Global) and [Tristan Phillips](https://sites.google.com/site/tristanphillipsmath/home).

# Structure of the Repository

## data

1. `diameter.csv` contains the simulation data on diameter results of the Randomly Oriented Divisor Graph.

2. `size_largest_scc_and_num_scc.csv` contains the simulation data on the size of the largest strongly connected component, and the number of strongly connected components of the Randomly Oriented Divisor Graph.

## plots

1. `diameter.jl` and `diameter.pdf` is the source code and image of **Figure 5** in the original paper.

2. `size_largest_scc_compare.jl` and `size_largest_scc_compare.pdf` is the source code and image of **Figure 4** in the original paper.

3. `size_largest_scc_single.jl` and `size_largest_scc_single.pdf` is the source code and image of **Figure 3** in the original paper.

## regression

1. `diameter.jl` is the source code used for symbolic regression and linear regression to find out how n affects the diameter of the largerst strongly connected component in the Randomly Oriented Divisor Graph.

## simulation

1. `diameter.jl` is the source code of the diameter simulation on the Randomly Oriented Divisor Graph. Results of the simulation can be found under the `data` folder.

2. `size_largest_scc_and_num_scc.jl` is the source code for calculating the size of the largest strongly connected component, and the number of strongly connected components of the Randomly Oriented Divisor Graph. Results of the simulation can be found under the `data` folder.

# Notes

The paper can be found by clicking on [this link](LINK TO PAPER TO BE FILLED IN LATER).

As we did not set a random seed during the simulation process, the data outcomes may be slightly different if run again. However, we do not think this will alter the results in a meaningful way, as the simulations were run multiple times to reduce the variance due to randomness.

The [algorithm to efficiently calculate diameters](https://link.springer.com/chapter/10.1007/978-3-642-30850-5_10) for Randomly Oriented Divisor Graphs was not implemented in Julia's [Graphs.jl](https://github.com/JuliaGraphs/Graphs.jl) package when the codes for diameter calculation were first written. However, users may now use the optimised `diameter()` function directly from the package now, as of [Graphs.jl v1.13.3](https://github.com/JuliaGraphs/Graphs.jl/releases/tag/v1.13.3). Therefore, we suggest that if anyone wants to simulate diameter calculation on Randomly Oriented Divisor Graphs, they should use the `diameter()` function directly, instead of the `diameter_exact_csr()` function as seen in the source codes of this repository.

# Contact

For any inquiries, please feel free to contact Jihyung Kim at [lovelow@yonsei.ac.kr](mailto:lovelow@yonsei.ac.kr)


