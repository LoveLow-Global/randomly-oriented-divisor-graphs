using SymbolicRegression
using CSV
using DataFrames
using Statistics
using Plots

files = ["data/diameter.csv"]

df = vcat([ CSV.read(f, DataFrame) for f in files ]...)

# Change to other p values as well
df = filter(row -> row.p == 0.4, df)

agg = combine(groupby(df, [:n, :p]), :diameter => mean => :mean_ratio)

X = Float64.(transpose(Matrix(agg[:, [:n]])))
y = agg[:, :mean_ratio] .|> Float64

# Symbolic Regression to discover potential non-linear relationships that govern 
# the graph's diameter as a function of n.

# After the running the code below, it will generate a folder for outputs and the csv file for the results.
println("Symbolic Regression on $(size(y, 1)) data points :")

options = Options(
    binary_operators=[+, -, *, /, ^],
    unary_operators=[log, exp, sqrt],
    npopulations=20,
    parsimony=0.001
)

hall_of_fame = EquationSearch(
    X, y, 
    niterations=100, 
    options=options,
    parallelism=:multithreading
)

dominating = calculate_pareto_frontier(X, y, hall_of_fame, options)

# The symbolic regression suggests a logarithmic relationship:
# diameter ≈ α log(n) + β (where α and β are constants).
# Next, we fit a linear regression model to this functional form and compute the MSE.

# Linear Regression

n_vals = vec(X)

transformed_n = log.(n_vals)

A = hcat(transformed_n, ones(length(n_vals)))
coeffs = A \ y

alpha = coeffs[1]
beta = coeffs[2]

println("Equation: y = $(alpha) * log(n) + $(beta)")

# Get the Mean Squared Error
predictions = A * coeffs
mse = sum((predictions .- y).^2) / length(y)
println("MSE: ", mse)