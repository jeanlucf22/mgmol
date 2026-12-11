// Copyright (c) 2017, Lawrence Livermore National Security, LLC and
// UT-Battelle, LLC.
// Produced at the Lawrence Livermore National Laboratory and the Oak Ridge
// National Laboratory.
// LLNL-CODE-743438
// All rights reserved.
// This file is part of MGmol. For details, see https://github.com/llnl/mgmol.
// Please also read this link https://github.com/llnl/mgmol/LICENSE

#ifndef MGMOL_PROJECTED_MATRICES2N_H
#define MGMOL_PROJECTED_MATRICES2N_H

#include "ProjectedMatrices.h"

template <class MatrixType>
class ProjectedMatrices2N : public ProjectedMatrices<MatrixType>
{
    int bdim_;
    MatrixType* work2N_;

public:
    ProjectedMatrices2N(
        const int ndim, const bool with_spin, const double width);

    ~ProjectedMatrices2N() override;

    void assignBlocksH(const MatrixType&, const MatrixType&, const MatrixType&,
        const MatrixType&);

    void iterativeUpdateDMwithEigenstates(
        const double occ_width, const bool flag_reduce_T = true);
    // Compute the eigenvalues (occ) and the eigenvectors (vect) of the density
    // matrix, taking the Gram matrix S=L*L^T into account:
    // vect is such that vect^T*S*vect=Id and vect^T*S*dm*S*vect=diag(occ)
    void diagonalizeDM(std::vector<double>& occ, MatrixType& vect)
    {
        // L^T*dm*L*U=occ*U
        ProjectedMatrices<MatrixType>::dm_->diagonalize(
            ProjectedMatrices<MatrixType>::gm_->getCholeskyL(), occ, vect);
        // vect=L^(-T)*U
        ProjectedMatrices<MatrixType>::gm_->solveLST(vect);
    }

    void computeEigenstates(MatrixType& vectors);
};

#endif
