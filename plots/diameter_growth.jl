using CSV
using DataFrames
using Statistics
using Plots
using Compose

files = ["data/diameter.csv"]

df = vcat([ CSV.read(f, DataFrame) for f in files ]...)

pval = 0.5
sub_df = @view df[abs.(df.p .- pval) .< 1e-12, :]

agg = combine(groupby(sub_df, :n), :diameter => mean => :mean_diameter)
sort!(agg, :n)

# least squares linear regression
log_n = log.(agg.n)
A = hcat(log_n, ones(length(log_n)))
coeffs = A \ agg.mean_diameter
a, b = coeffs[1], coeffs[2]

println("Fitted model: diameter ≈ $(round(a, digits=6))·ln(n) + $(round(b, digits=4))")

plt = plot(dpi = 600, size = (1200, 500),
      left_margin = 5mm, bottom_margin = 5mm)

plot!(plt,
      agg.n,
      agg.mean_diameter;
      label      = "", 
      color      = :black,
      marker     = :circle,
      markersize = 3,        
      linecolor  = :transparent)

trend_n = range(minimum(agg.n), maximum(agg.n), length=100)
trend_y = a .* log.(trend_n) .+ b

plot!(plt,
      trend_n,
      trend_y;
      label      = "", 
      color      = :black,
      linestyle  = :solid,
      alpha      = 0.5,
      lw         = 1)

xlabel!(plt, "N")
ylabel!(plt, "Average Diameter")
display(plt)

savefig(plt, "plots/diameter_growth.pdf")