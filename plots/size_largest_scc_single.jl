using CSV
using DataFrames
using Statistics
using Plots
using Compose

const FIRST_PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71]

function get_primorial(d::Int)
    d == 0 && return 1
    # Use BigInt to be safe against overflow on huge N (though not necessary)
    return prod(BigInt.(FIRST_PRIMES[1:min(d, length(FIRST_PRIMES))]))
end

# Calculates the maximum ratio lower bound over x
function cor5_lower_bound_ratio(N::Int, ρ::Float64)
    best_ratio = 0.0
    x = 0
    
    while true
        d = ceil(Int, log2(x + 2))
        pd_prim = get_primorial(d)
        
        # If the primorial exceeds N, the floor function evaluates to 0
        # Since pd_prim is non-decreasing with x, all future bounds will be 0
        if pd_prim > N
            break
        end
        
        # Ratio bounds based on Cor 5
        ratio_term1 = floor(N / pd_prim) / N
        ratio_term2 = 1.0 - ρ * (2*ρ - ρ^2)^x - (1.0 - ρ) * (1.0 - ρ^2)^x
        
        current_ratio = ratio_term1 * ratio_term2
        
        if current_ratio > best_ratio
            best_ratio = current_ratio
        end
        
        x += 1
    end
    
    return best_ratio
end

files = ["data/size_largest_scc_and_num_scc.csv"]

df = vcat([ CSV.read(f, DataFrame) for f in files ]...)

df.r = df.size_lcc ./ df.n
agg = combine(groupby(df, [:n, :p]), :r => mean => :mean_ratio)
sort!(agg, [:n, :p])

plt = plot(dpi = 600, size = (1200, 500),
      left_margin = 5mm, bottom_margin = 5mm)
      
# change value to check for other ρ values
pval = 0.5

sub = @view agg[agg.p .== pval, :]

plot!(plt,
      sub.n,
      sub.mean_ratio;
      label      = "Empirical (ρ = $(pval))", 
      color      = :black,
      marker     = :circle,
      markersize = 0,        
      lw         = 2)

lb_ratios = [cor5_lower_bound_ratio(n, pval) for n in sub.n]

plot!(plt,
      sub.n,
      lb_ratios;
      label      = "Lower Bound (Cor. 5)", 
      color      = :red,
      linestyle  = :solid,
      lw         = 2)

# You can change the Labels here
plot!(plt, ylim=(0, 1.0), legend=false)
xlabel!(plt, "N")
ylabel!(plt, "Largest SCC size / N")
#title!(plt, "Largest SCC ratio (ρ = 0.5)")
display(plt)

savefig(plt, "plots/size_largest_scc_single_plot.pdf")