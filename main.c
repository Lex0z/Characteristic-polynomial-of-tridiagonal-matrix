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

static Polynom* characteristicPolynomialTridiagonal(Matrix* T) {
    if (T == NULL) return NULL;
    int n = T->n;
    Polynom* prev2 = newPolynom(n+1);
    Polynom* prev1 = newPolynom(n+1);
    if (prev2 == NULL || prev1 == NULL) {
        if (prev2 != NULL) freePolynom(prev2);
        if (prev1 != NULL) freePolynom(prev1);
        return NULL;
    }
    prev2->d[0] = 1;
    prev1->d[0] = T->d[0];
    prev1->d[1] = -1;

    Polynom* pcurr = newPolynom(n+1);
    Polynom* t1 = newPolynom(1);
    Polynom* t2 = newPolynom(0);
    Polynom* temp = newPolynom(n+1);
    if (pcurr == NULL) return NULL;
    for (int m = 2; m <= n; m++) {
        int i = m - 1;
        double diag = T->d[i*n + i];
        double upper = T->d[(i-1)*n + i];
        double lower = T->d[i*n + i-1];

        t1->d[0] = diag;
        t1->d[1] = -1;

        t2->d[0] = -upper*lower;

        if (!mulPolynom(t1, prev1, pcurr) || !mulPolynom(t2,prev2,temp)) return NULL;
        if (!addPolynom(pcurr, temp, pcurr)) return NULL;

        printf("\nk = %d, a = %e, b = %e, c = %e\n", m, diag, upper, lower);
        printPolynom(prev2);
        printPolynom(t2);
        printPolynom(prev1);
        printPolynom(t1);
        printPolynom(pcurr);

        temp = prev2;
        prev2 = prev1;
        prev1 = pcurr;
        pcurr = temp;
        temp = NULL;
    }
    return prev1;
}

int main(void) {
    srand(1);
    Matrix* temp = createRandomMatrix(1,N,0,5);
    double* clustered = temp->d;
    free(temp);
    temp = createRandomMatrix(1,N,0,50);
    double* well_separeted = temp->d;
    free(temp);

    Matrix* D = builtDMatrix(N, clustered);
    Matrix* Q = createQMatrix(N);
    Matrix* Qt = transposeMatrix(Q);
    Matrix* A_clustered = buildAMatrix(Q, D,Qt );
    freeMatrix(D);

    Matrix* T = tridiagonalizeSymmetric(A_clustered);
    printMatrix(T, "T");
    Polynom* p_clustered = characteristicPolynomialTridiagonal(T);
    printPolynom(p_clustered);


    D = builtDMatrix(N, well_separeted);
    Matrix* A_well_separeted = buildAMatrix(Q, D, Qt);


    return 0;
}
