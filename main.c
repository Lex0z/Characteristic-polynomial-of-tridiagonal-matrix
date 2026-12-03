#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "QR.h"
#include "Polynoms.h"
#include "MemoryManager.h"

#ifndef PROJECT_ROOT_DIR
#define PROJECT_ROOT_DIR "."
#endif

#define N 30

typedef struct {
    double abs_error;
    double rel_error;
    double time_ms;
} TestResult;

static int openCsv(const char* relativePath, char* path, size_t pathSize, FILE** output)
{
    snprintf(path, pathSize, "%s/%s", PROJECT_ROOT_DIR, relativePath);
    // printf("%s\n", path);
    *output = fopen(path, "w");
    if (*output == NULL) {
        perror(relativePath);
        return 0;
    }
    return 1;
}

static void saveResult( FILE* file, const char* test, int n, double perturbation, int repeat, const TestResult* result) {
    fprintf(file, "%s,%d,%.2f,%d,%.12e,%.12e,%.6f\n", test, n, perturbation, repeat, result->abs_error, result->rel_error, result->time_ms);
}

static void writeHead(FILE* file) {
    fprintf(file, "test,n,perturbation,repeat,abs_error,rel_error,time_ms\n");
}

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

static Matrix* PolynomToVector(const Polynom* p) {
    if (p == NULL) return NULL;

    Matrix* V = newMatrix(p->n + 1, 1);
    if (V == NULL) return NULL;

    for (int i = 0; i <= p->n; ++i) {
        V->d[i] = p->d[i];
    }

    return V;
}

static double randomSigned(void) {
    return 2.0 * ( ((double)rand() + 0.5) / ((double)RAND_MAX + 1.0) ) - 1.0;
}

static Matrix* createPerturbationDirection(const Matrix* T) {
    if (T == NULL || T->n != T->m) return NULL;

    int n = T->n;
    Matrix* E = newMatrix(n, n);

    if (E == NULL) return NULL;

    for (int i = 0; i < n * n; ++i) {
        E->d[i] = 0.0;
    }

    for (int i = 0; i < n; ++i) {
        E->d[i * n + i] = randomSigned();

        if (i < n - 1) {
            E->d[i * n + i + 1] = randomSigned();
            E->d[(i + 1) * n + i] = randomSigned();
        }
    }

    double normE = frobeniusNorm(E);
    double normT = frobeniusNorm(T);

    if (normE == 0.0 || normT == 0.0 || !isfinite(normE) || !isfinite(normT)) {
        freeMatrix(E);
        return NULL;
        }

    double scale = normT / normE;

    for (int i = 0; i < n * n; ++i) {
        E->d[i] *= scale;
    }

    return E;
}

static Matrix* applyPerturbation(const Matrix* T, const Matrix* E, double percentage) {
    if (T == NULL || E == NULL || T->n != T->m || E->n != T->n || E->m != T->m || percentage < 0.0) { return NULL; }

    Matrix* result = copyMatrix(T);
    if (result == NULL) return NULL;

    double p = percentage / 100.0;

    for (int i = 0; i < T->n; ++i) {
        result->d[i * T->n + i] += p * E->d[i * T->n + i];

        if (i < T->n-1) {
            result->d[i*T->n + i+1] += p * E->d[i*T->n + i+1];
            result->d[(i+1)*T->n + i] += p * E->d[(i+1)*T->n + i];
        }
    }

    return result;
}

static Matrix* buildSymmetricTridiagonal( int n, const double* eigenvalues) {
    if (n <= 0 || eigenvalues == NULL) return NULL;
    Matrix* D = builtDMatrix(n, eigenvalues);
    Matrix* Q = createQMatrix(n);
    Matrix* Qt = transposeMatrix(Q);
    Matrix* A = buildAMatrix(Q, D,Qt );

    freeMatrix(D);
    freeMatrix(Q);
    freeMatrix(Qt);

    if (!A) return NULL;

    Matrix* T = tridiagonalizeSymmetric(A);
    freeMatrix(A);

    return T;
}

static Matrix* buildNonsymmetricTridiagonal( const Matrix* T) {
    if (!T) return NULL;
    int n = T->n;
    Matrix* s = createRandomMatrix(n,1,0.5,1.5);
    if (!s) return NULL;
    Matrix* res = DissymmetrizationMatrix(T, s->d);
    freeMatrix(s);
    return res;
}

static int calculateError(const Polynom* reference, const Polynom* calculated, double* absError, double* relError) {
    if (!reference || !calculated || !absError || !relError || reference->n != calculated->n) { return 0; }

    Matrix* referenceVector = PolynomToVector(reference);
    Matrix* calculatedVector = PolynomToVector(calculated);

    if (!referenceVector || !calculatedVector) {
        freeMatrix(referenceVector);
        freeMatrix(calculatedVector);
        return 0;
    }

    double referenceNorm = normVector2(referenceVector);

    *absError = vectorDifferenceNorm(referenceVector, calculatedVector);

    *relError = referenceNorm > 0.0 ? *absError / referenceNorm : NAN;

    freeMatrix(referenceVector);
    freeMatrix(calculatedVector);

    return isfinite(*absError) && isfinite(*relError);
}

static double randomRange(double min, double max) {
    return min + ((double)rand() / RAND_MAX) * (max - min);
}

static Matrix* generateEigenvalues(int n, double step, double variation) {
    if (n <= 0 || step <= 0.0 || variation < 0.0) {
        return NULL;
    }

    Matrix* roots = newMatrix(1, n);
    if (!roots) return NULL;

    for (int i = 0; i < n; ++i) {
        roots->d[i] = 1.0 + step * i + randomRange(-variation, variation);
    }

    return roots;
}

static int runSpectrumTest(const char* testName, int n, const Matrix* roots, int nonsymmetric, int cur_repeat, FILE* file){
    if (!roots || roots->n * roots->m != n) return 0;

    Matrix* T = buildSymmetricTridiagonal(n, roots->d);
    if (!T) return 0;

    if (nonsymmetric) {
        Matrix* T2 = buildNonsymmetricTridiagonal(T);

        freeMatrix(T);
        T = T2;

        if (!T) return 0;
    }

    Polynom* reference = buildPolynomFromRoots(n, roots->d);
    if (!reference) {
        freeMatrix(T);
        return 0;
    }

    clock_t start = clock();

    Polynom* calculated = characteristicPolynomialTridiagonal(T);

    clock_t end = clock();

    if (!calculated) {
        freeMatrix(T);
        freePolynom(reference);
        return 0;
    }

    TestResult result;

    int success = calculateError(reference, calculated, &result.abs_error, &result.rel_error);

    result.time_ms = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;

    if (success) {
        saveResult(file, testName, n, 0.0, cur_repeat, &result);
    }

    freeMatrix(T);
    freePolynom(reference);
    freePolynom(calculated);

    return success;
}

static Polynom* characteristicPolynomialLongDouble(
    const Matrix* T
) {
    if (!T || T->n != T->m || T->n <= 0) {
        return NULL;
    }

    int n = T->n;

    long double* prev2 = calloc(n + 1, sizeof(long double));
    long double* prev1 = calloc(n + 1, sizeof(long double));
    long double* curr = calloc(n + 1, sizeof(long double));

    if (!prev2 || !prev1 || !curr) {
        free(prev2);
        free(prev1);
        free(curr);
        return NULL;
    }

    // P0(x) = 1
    prev2[0] = 1.0L;

    // P1(x) = a11 - x
    prev1[0] = (long double)T->d[0];
    prev1[1] = -1.0L;

    for (int k = 2; k <= n; ++k) {
        int i = k - 1;

        long double diag = (long double)T->d[i * n + i];

        long double upper = (long double)T->d[(i - 1) * n + i];

        long double lower = (long double)T->d[i * n + i - 1];

        long double product = upper * lower;

        for (int j = 0; j <= k; ++j) {
            long double a = (j <= k - 1) ? diag * prev1[j] : 0.0L;

            long double b = (j > 0) ? prev1[j - 1] : 0.0L;

            long double c = (j <= k - 2) ? product * prev2[j] : 0.0L;

            curr[j] = a - b - c;
        }

        long double* temp = prev2;
        prev2 = prev1;
        prev1 = curr;
        curr = temp;
    }

    Polynom* result = newPolynom(n);

    if (result) {
        for (int i = 0; i <= n; ++i) {
            result->d[i] = (double)prev1[i];
        }
    }

    free(prev2);
    free(prev1);
    free(curr);

    return result;
}

static void experimentMethod(int repeats) {
    if (repeats <= 0) return;


    FILE* file = NULL;
    char path[1024];
    if (!openCsv("Data/methods.csv", path, sizeof(path), &file)) { return; }

    writeHead(file);

    const int n = 10;

    for (int r = 1; r <= repeats; ++r) {

        // Плохоотделимые собственные значения
        Matrix* clustered = generateEigenvalues(n, 0.01, 0.002);

        if (clustered) {
            runSpectrumTest("symmetric_clustered", n, clustered, 0, r, file);
            runSpectrumTest("nonsymmetric_clustered", n, clustered, 1, r, file);

            freeMatrix(clustered);
        }

        // Хорошоотделимые собственные значения
        Matrix* separated = generateEigenvalues(n, 0.5, 0.05);
        if (separated) {
            runSpectrumTest("nonsymmetric_separated", n, separated, 1, r, file);
            runSpectrumTest("symmetric_separated", n, separated, 0, r, file);

            freeMatrix(separated);
        }
    }

    fclose(file);
}

static void experimentDimension(int repeats) {
    if (repeats <= 0) return;

    FILE* file = NULL;
    char path[1024];
    if (!openCsv("Data/dimension.csv", path, sizeof(path), &file)) { return; }

    writeHead(file);

    for (int n = 2; n <= 20; ++n) {

        for (int r = 1; r <= repeats; ++r) {

            Matrix* roots = createRandomMatrix(1, n, 0.0, 1.0);

            if (!roots) continue;

            runSpectrumTest("dimension", n, roots, 1, r, file);

            freeMatrix(roots);
        }
    }

    fclose(file);
}

static void experimentPerturbation(int repeats) {
    if (repeats <= 0) return;

    FILE* file = NULL;
    char path[1024];
    if (!openCsv("Data/perturbation.csv", path, sizeof(path), &file)) { return; }

    writeHead(file);

    const int n = 10;

    // const double perturbations[] = { 0.0, 1.0, 2.0, 5.0, 10.0 };

    const int count = 10;

    // Создаём исходную матрицу ОДИН раз
    Matrix* roots = createRandomMatrix(1, n, 0.0, 1.0);

    if (!roots) {
        fclose(file);
        return;
    }

    // Polynom* reference = buildPolynomFromRoots(n, roots->d);

    Matrix* T = buildSymmetricTridiagonal(n, roots->d);
    freeMatrix(roots);

    if (!T) {
        fclose(file);
        return;
    }

    Matrix* T0 = buildNonsymmetricTridiagonal(T);
    freeMatrix(T);

    if (!T0) {
        fclose(file);
        return;
    }

    for (int r = 1; r <= repeats; ++r) {

        // Одно направление возмущения на все пять процентов
        Matrix* E = createPerturbationDirection(T0);

        if (!E) continue;

        for (int i = 0; i < count; ++i) {
            // double p = perturbations[i];
            double p = (double)i;

            Matrix* Tp = applyPerturbation(T0, E, p);

            if (!Tp) continue;

            // Вычисление основным алгоритмом
            clock_t start = clock();

            Polynom* calculated = characteristicPolynomialTridiagonal(Tp);

            clock_t end = clock();

            // Контрольное вычисление
            Polynom* reference = characteristicPolynomialLongDouble(Tp);

            if (!calculated || !reference) {
                freePolynom(calculated);
                freePolynom(reference);
                freeMatrix(Tp);
                continue;
            }

            TestResult result;

            int success = calculateError(reference, calculated, &result.abs_error, &result.rel_error);

            result.time_ms = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;

            if (success) { saveResult(file, "perturbation", n, p, r, &result); }

            freePolynom(calculated);
            freePolynom(reference);
            freeMatrix(Tp);
        }
        freeMatrix(E);
    }
    freeMatrix(T0);
    fclose(file);
}

int main(void) {
    LDBL_MANT_DIG;
    DBL_MANT_DIG;
    DBL_EPSILON;
    FLT_MANT_DIG;
    srand(1);

    experimentMethod(N);
    experimentDimension(N);
    experimentPerturbation(N);

    cleanupMemory();

    printf("Experiments completed.\n");

    return 0;
}
