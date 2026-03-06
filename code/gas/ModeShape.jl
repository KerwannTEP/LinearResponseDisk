function find_eigenmode(omega::ComplexF64, nbasis::Int64, model::ModelGas, tables_basis::TableBasis, matrix_arrays::MatrixArrays)# where T

    # M[omega] a = a

    matrixP = zeros(ComplexF64, nbasis, nbasis)
    matrixL = zeros(ComplexF64, nbasis, nbasis)

    fill_matrix_P_opti!(matrixP, omega, model, tables_basis, matrix_arrays)
    fill_matrix_L_opti!(matrixL, omega, model, tables_basis, matrix_arrays)

    matrix_M = matrixP + matrixL

    eigenvalues = eigvals(matrix_M)
    eigenvectors = eigvecs(matrix_M)

    # Find which one is the eigenvalue 1 (in practise, take the closest)
    dist2_min = Inf 
    index = 1
    for k=1:nbasis
        dist2 = abs2(eigenvalues[k] - 1.0)
        if (dist2 < dist2_min)
            index = k
            dist2_min = dist2
        end
    end

    println("Selected eigenvalue : $(eigenvalues[index])")

    return eigenvectors[:, index]

end