#include "QR.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>

Matrix* backwardSM(const Matrix* T, const Matrix* y, long* IterCount) {
    if (T == NULL || y == NULL || T->n != T->m || y->n != T->n || y->m != 1) {
        return NULL;
    }

    const int n = T->n;
    Matrix* x = newMatrix(n, 1);
    if (x == NULL || x->d == NULL) {
        if (x != NULL) freeMatrix(x);
        return NULL;
    }

    double scale = 0.0;
    for (int i = 0; i < n; ++i) {
        double value = fabs(T->d[i * T->m + i]);
        if (value > scale) scale = value;
    }
    const double tolerance = DBL_EPSILON * (double)n * scale;

    for (int i = n - 1; i >= 0; --i) {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j) {
            sum += T->d[i * T->m + j] * x->d[j];
            if (IterCount != NULL) *IterCount += 2; // multiply and addition
        }

        const double diagonal = T->d[i * T->m + i];
        if (!isfinite(diagonal) || fabs(diagonal) <= tolerance) {
            freeMatrix(x);
            return NULL;
        }
        x->d[i] = (y->d[i] - sum) / diagonal;
        if (IterCount != NULL) *IterCount += 2; // subtraction and division
    }
    return x;
}

Matrix* createQMatrix(int n) {
    if (n <= 0) return NULL;
    Matrix* W = createRandomMatrix(n, 1,0,1);
    if (W == NULL) return NULL;

    double norm2 = 0.0;
    for (int i = 0; i < n; ++i) norm2 += W->d[i] * W->d[i];
    norm2 = sqrt(norm2);
    if (norm2 == 0.0) {
        freeMatrix(W);
        return NULL;
    }
    for (int i = 0; i < n; ++i) W->d[i] /= norm2;

    Matrix* Q = newMatrix(n, n);
    if (Q == NULL || Q->d == NULL) {
        if (Q != NULL) freeMatrix(Q);
        freeMatrix(W);
        return NULL;
    }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const double identity = (i == j) ? 1.0 : 0.0;
            Q->d[i * n + j] = identity - 2.0 * W->d[i] * W->d[j];
        }
    }
    freeMatrix(W);
    return Q;
}

Matrix* builtDMatrix(const int n, const double* eigenvalue) {
    if (n<=0 || eigenvalue == NULL) return NULL;
    Matrix* D = newMatrix(n, n);
    if (D == NULL) { return NULL; }
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) D->d[i * n + j] = 0.0;
        D->d[i * n + i] = eigenvalue[i];
    }
    return D;
}

Matrix* tridiagonalizeSymmetric(const Matrix* A) {
    if (A == NULL || A->d == NULL || A->n != A->m) { return NULL; }
    int n = A->n;
    Matrix* T = copyMatrix(A);
    if (T == NULL || T->d == NULL) { return  NULL; }

    for (int k = 0; k < n - 2; ++k) {
        for (int i = n - 1; i > k + 1; --i) {
            int p = i - 1;
            int q = i;

            double a = T->d[p * n + k];
            double b = T->d[q * n + k];

            double r = hypot(a, b);

            if (r == 0.0) {
                continue;
            }

            double c = a / r;
            double s = b / r;

            for (int j = 0; j < n; ++j) {
                const double upper = T->d[p * n + j];
                const double lower = T->d[q * n + j];
                T->d[p * n + j] = c * upper + s * lower;
                T->d[q * n + j] = -s * upper + c * lower;
            }

            for (int j = 0; j < n; ++j) {
                const double upper = T->d[j * n + p];
                const double lower = T->d[j * n + q];
                T->d[j * n + p] = c * upper + s * lower;
                T->d[j * n + q] = -s * upper + c * lower;
            }

            T->d[q * n + k] = 0.0;
            T->d[k * n + q] = 0.0;
        }
    }

    return  T;
}
