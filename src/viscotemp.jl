

#using Pkg

#Pkg.add("QuadGk")
#Pkg.add("DataFrames")
#using DataFrames
#using QuadGk

struct ViscoModel
    ## Maxwell 1 element
    E∞::Float64
    E1::Float64
    τ1::Float64
    
end



function simulate_stress(Model,ϵ,dϵdt)

    ## Prony
    E∞=Model[1]
    E1=Model[2]
    τ1=Model[3]
    
    time= ϵ./dϵdt


    function stress(t,ϵ,dϵdt)


        function E_t(t)
        
            E = E∞ + E1*exp(−t/τ1)
            return E
        end
    
        integrand(ξ) = E_t(t-ξ) * dϵdt

        σ = quadgk(integrand, 0, t)[1]
        
        return σ
    end

    σ_model = [stress(t, ϵ, dϵdt) for t in time]
    

    return σ_model
end


# Objective function to be minimized (difference between model and experimental data)
function objective_function(Model,σ_exp,ϵ_exp,dϵdt)
    total_error=0
        for i in 1:length(σ_exp)
            σ_sim    = simulate_stress(Model, ϵ_exp[i],dϵdt[i])
            
            J = sum(((σ_sim .- σ_exp[i])/maximum(σ_exp[i])).^2)
            
            
            E_model= cov(ϵ_exp[i], σ_sim) / var(ϵ_exp[i])
            E_exp= cov(ϵ_exp[i], σ_exp[i]) / var(ϵ_exp[i])

            J_E= ((E_model-E_exp)/E_exp)^2

            total_error = total_error+J+J_E
        end

    return total_error
end

# Main optimization function

function optimize_model(Model_init,σ_exp,ϵ_exp,dϵdt,lower_bounds,upper_bounds,iterations_max)
    

    # Define the objective function with fixed experimental data
    obj(Model_fit) = objective_function(Model_fit,σ_exp,ϵ_exp,dϵdt)
    
    # Perform optimization using L-BFGS 
    result = optimize(obj, 
                     lower_bounds, 
                     upper_bounds, 
                     Model_init, 
                     Fminbox(LBFGS()),
                     Optim.Options(iterations=iterations_max, show_trace=true))
    
    # Extract optimized parameters
    optimized_params = Optim.minimizer(result)
    minimum_error = Optim.minimum(result)
    
    return optimized_params, minimum_error
end


########### Optimization algorithm ###############

function main(Model0,σ_exp,ϵ_exp,dϵdt,lower_bounds,upper_bounds,iterations_max)
    
    # Run optimization
    Model_init=[Model0.E∞,Model0.E1,Model0.τ1]

    optimized_params, error = optimize_model(Model_init,σ_exp,ϵ_exp,dϵdt,lower_bounds,upper_bounds,iterations_max)
    return optimized_params,error
end

function filter_range(df::DataFrame, column::String, low, high)
    return filter(row -> low ≤ row[column] ≤ high, df)
end

