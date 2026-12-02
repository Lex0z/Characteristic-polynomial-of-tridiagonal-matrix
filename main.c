#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "QR.h"

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

#define N 10

static Matrix* buildAMatrix(const int n, const double* eigenvalues) {
    Matrix* Q = createQMatrix(n);
    Matrix* D = builtDMatrix(n, eigenvalues);
    if (Q == NULL || D == NULL) {
        if (Q != NULL) freeMatrix(Q);
        if (D != NULL) freeMatrix(D);
        return NULL;
    }

    Matrix* QD = multiplyMatrix(Q, D);
    Matrix* Qt = transposeMatrix(Q);
    Matrix* A = NULL;
    if (QD != NULL && Qt != NULL) A = multiplyMatrix(QD, Qt);

    freeMatrix(Q);
    freeMatrix(D);
    freeMatrix(QD);
    freeMatrix(Qt);
    return A;
}

static Matrix* DissymmetrizationMatrix (const Matrix* A, const double* s) {
    if (A == NULL || s == NULL) return NULL;
    int n = A->n;
    Matrix* T = copyMatrix(A);
    if (T == NULL) return NULL;
    for (int i = 0; i < n; ++i) {
        if (i != 0) {
            T->d[i*n + i-1]*= s[i]/s[i-1];
        }
        if (i != n-1) {
            T->d[i*n + i+1]*= s[i]/s[i+1];
        }
    }
    return T;
}

int main(void) {
    srand(1);


    return 0;
}
