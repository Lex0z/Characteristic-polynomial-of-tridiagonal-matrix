#ifndef SLAE_QR_ROTATION_QR_H
#define SLAE_QR_ROTATION_QR_H

#include "Matrixs.h"

/* Back substitution for an upper-triangular matrix T and transformed RHS y. */
Matrix* backwardSM(const Matrix* T, const Matrix* y, long* IterCount);

/* Helpers for reproducible numerical experiments. */
Matrix* createQMatrix(int n);
Matrix* builtDMatrix( int n, const double* eigenvalue);
Matrix* createXVector(int n);

Matrix* tridiagonalizeSymmetric(const Matrix* A);

#endif
