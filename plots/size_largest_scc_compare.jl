using CSV
using DataFrames
using Statistics
using Plots
using Compose

files = ["data/size_largest_scc_and_num_scc.csv"]

df = vcat([ CSV.read(f, DataFrame) for f in files ]...)

# Calculate the ratio of Largest SCC size to n
df.r = df.size_lcc ./ df.n
agg = combine(groupby(df, [:n, :p]), :r => mean => :mean_ratio)
sort!(agg, [:n, :p])

ps     = sort(unique(agg.p))
colors = palette(:Dark2, length(ps))

plt = plot(dpi = 600, size = (1200, 500),
      left_margin = 5mm, bottom_margin = 5mm)

for (i, pval) in enumerate(ps)
    col = colors[i]
    sub = @view agg[agg.p .== pval, :]
    
    plot!(plt,
          sub.n,
          sub.mean_ratio;
          label      = "ρ = $(pval)",
          color      = col,
          marker     = :circle,
          markersize = 0,
          lw         = 2)
end

plot!(plt, ylim=(0, 1.0))

# You can change the Labels here
xlabel!(plt, "N")
ylabel!(plt, "Largest SCC size / N")
#title!(plt, "Largest SCC ratio across varying n")
display(plt)

savefig(plt, "plots/size_largest_scc_compare_plot.pdf")