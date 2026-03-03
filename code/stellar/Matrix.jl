import LinearResponse

include("Model.jl")


# call the function to construct W matrices
LinearResponse.RunWmat(model,FHT,basis,params)

# call the function to compute G(u) functions
LinearResponse.RunGfunc(distributionfunction,FHT,params)

# call the function to compute Xi decomposition coefficients
LinearResponse.compute_response_coefficients(FHT,params)


matrixH, tabaHcoef, tabωminωmax = LinearResponse.PrepareM(params)
matrixI = LinearResponse.make_identity_matrix(params.nradial)


function fill_matrix_H!(matrixH::Array, omega::T) where T

    fill!(matrixH,0.0 + 0.0*im)
    LinearResponse.tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    return nothing 

end