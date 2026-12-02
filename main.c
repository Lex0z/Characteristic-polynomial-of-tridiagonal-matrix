#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "QR.h"
#include "Polynoms.h"

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

#define N 10

static Matrix* buildAMatrix(const Matrix* Q, const Matrix* D, const Matrix* Qt) {
    if (Q == NULL || D == NULL || Qt == NULL) { return NULL; }

    Matrix* QD = multiplyMatrix(Q, D);
    Matrix* A = NULL;
    if (QD != NULL ) A = multiplyMatrix(QD, Qt);

    freeMatrix(QD);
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
    if (T == NULL || T->n <= 0) return NULL;

    int n = T->n;

    Polynom* prev2 = newPolynom(0);
    Polynom* prev1 = newPolynom(1);
    Polynom* curr  = newPolynom(0);
    Polynom* temp  = newPolynom(0);

    Polynom* t1 = newPolynom(1);
    Polynom* t2 = newPolynom(0);

    if (!prev2 || !prev1 || !curr || !temp || !t1 || !t2) {
        if (prev2) freePolynom(prev2);
        if (prev1) freePolynom(prev1);
        if (curr)  freePolynom(curr);
        if (temp)  freePolynom(temp);
        if (t1)    freePolynom(t1);
        if (t2)    freePolynom(t2);
        return NULL;
    }

    // p0 = 1
    prev2->d[0] = 1.0;

    // p1 = a0 - x
    prev1->d[0] = T->d[0];
    prev1->d[1] = -1.0;

    for (int m = 2; m <= n; m++) {
        int i = m - 1;

        double diag  = T->d[i*n + i];
        double upper = T->d[(i-1)*n + i];
        double lower = T->d[i*n + (i-1)];

        // t1 = diag - x
        t1->d[0] = diag;
        t1->d[1] = -1.0;

        // t2 = -upper * lower
        t2->d[0] = -upper * lower;

        // curr = t1 * prev1 + t2 * prev2
        if (!mulPolynom(t1, prev1, curr)) return NULL;
        if (!mulPolynom(t2, prev2, temp)) return NULL;
        if (!addPolynom(curr, temp, curr)) return NULL;

        Polynom* oldPrev2 = prev2;
        prev2 = prev1;
        prev1 = curr;
        curr = oldPrev2;
    }

    freePolynom(prev2);
    freePolynom(curr);
    freePolynom(temp);
    freePolynom(t1);
    freePolynom(t2);

    return prev1;
}

Matrix* PolynomToVector(const Polynom* p) {
    if (p == NULL) return NULL;
    int n = p->n;
    Matrix* V = newMatrix(n, 1);
    if (V == NULL) return NULL;
    for (int i = 0; i < n; ++i) {
        V->d[i] = p->d[i];
    }
    return V;
}

void testMethod() {

}

int main(void) {
    srand(1);
    Matrix* temp = createRandomMatrix(1,N,0,5);
    double* clustered = temp->d;
    Polynom* clustered_polynom = buildPolynomFromRoots(N, clustered);
    free(temp);
    temp = createRandomMatrix(1,N,0,50);
    double* well_separeted = temp->d;
    Polynom* sep_polynom = buildPolynomFromRoots(N, well_separeted);
    free(temp);

    Matrix* D = builtDMatrix(N, clustered);
    Matrix* Q = createQMatrix(N);
    Matrix* Qt = transposeMatrix(Q);
    Matrix* A_clustered = buildAMatrix(Q, D,Qt );
    freeMatrix(D);

    Matrix* T = tridiagonalizeSymmetric(A_clustered);
    printMatrix(T, "T");
    Polynom* p_clustered = characteristicPolynomialTridiagonal(T);
    Matrix* d1 = PolynomToVector(p_clustered);
    printPolynom(p_clustered);
    printPolynom(clustered_polynom);

    Matrix* d0 = PolynomToVector(clustered_polynom);

    printf("e = %e\n",vectorDifferenceNorm(d0, d1));


    D = builtDMatrix(N, well_separeted);
    Matrix* A_well_separeted = buildAMatrix(Q, D, Qt);


    return 0;
}
