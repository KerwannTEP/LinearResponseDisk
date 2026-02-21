import LinearResponse

include("Model.jl")



# call the function to construct W matrices
LinearResponse.RunWmat(ψ,dψ,d2ψ,FHT,basis,params)

# call the function to compute G(u) functions
LinearResponse.RunGfunc(ndFdJ,FHT,params)

# call the function to compute Xi decomposition coefficients
LinearResponse.RunAXi(FHT,params)

matrixH, tabaHcoef, tabωminωmax = PrepareM(params)
# IMat = makeIMat(params.nradial)


function fill_matrix_H!(matrixH::Array, omega::T) where T

    tabM!(omega,matrixH,tabaHcoef,tabωminωmax,FHT,params)

    return nothing 

end