//
// Created by Алексей on 02.12.2026.
//

#include "Polynoms.h"
#include "MemoryManager.h"

#include <stdio.h>
#include <stdlib.h>

Polynom* newPolynom(const int n) {
    Polynom* p = (Polynom*)malloc(sizeof(Polynom));
    double* d = (double*)calloc(n+1, sizeof(double));
    if (d == NULL || p == NULL) {
        if (d != NULL) free(d);
        if (p != NULL) free(p);
        return NULL;
    }
    p->n = n;
    p->d = d;

    if (!trackPolynom(p)) {
        free(p->d);
        free(p);
        return NULL;
    }

    return p;
}

Polynom* createPolynom(int n, const double* d) {
    if (n < 0 || d == NULL) return NULL;

    Polynom* p = newPolynom(n);
    if (p == NULL) return NULL;

    for (int i = 0; i <= n; ++i) {
        p->d[i] = d[i];
    }

    return p;
}

Polynom* copyPolynom(const Polynom* p) {
    if (p == NULL) return NULL;

    return createPolynom(p->n, p->d);
}

int addPolynom(const Polynom* p1, const Polynom* p2, Polynom* result) {
    if (!p1 || !p2 || !result || !p1->d || !p2->d || !result->d) { return 0; }

    int n = (p1->n > p2->n) ? p1->n : p2->n;

    double* d = calloc((size_t)n + 1, sizeof(double));
    if (!d) return 0;

    for (int i = 0; i <= n; ++i) {
        double a = (i <= p1->n) ? p1->d[i] : 0.0;
        double b = (i <= p2->n) ? p2->d[i] : 0.0;

        d[i] = a + b;
    }

    free(result->d);

    result->d = d;
    result->n = n;

    return 1;
}

int mulPolynom(const Polynom* p1, const Polynom* p2, Polynom* result) {
    if (p1 == NULL || p2 == NULL || p1->d == NULL || p2->d == NULL) { return  0; }
    int n1 = p1->n;
    int n2 = p2->n;

    double* d = calloc((size_t)(n1 + n2 + 1), sizeof(double));
    for (int i = 0; i < n1+1; i++) {
        for (int j = 0; j < n2+1; j++) {
            d[i+j] += p1->d[i] * p2->d[j];
        }
    }

    free(result->d);
    result->d = d;
    result->n = n1+n1;
    return 1;
}

void freePolynom(Polynom* p) {
    if (p == NULL) return;

    untrackPolynom(p);

    free(p->d);
    free(p);
}

void printPolynom(const Polynom* p) {
    if (p == NULL) return;
    int n = p->n;
    printf("Polynomial power of %d:\n", n);
    for (int i = 0; i < n+1; i++) {
        printf("%.2e ", p->d[i]);
    }
    printf("\n");
}

Polynom* buildPolynomFromRoots(int n, const double* d) {
    if (n < 0) return NULL;
    if (n > 0 && d == NULL) return NULL;

    Polynom* p = newPolynom(n);
    if (p == NULL) return NULL;

    // Начинаем с полинома 1
    p->d[0] = 1.0;

    int deg = 0; // текущая степень полинома

    for (int k = 0; k < n; k++) {
        double r = d[k];

        p->d[deg + 1] = p->d[deg];

        for (int i = deg; i >= 1; i--) {
            p->d[i] = p->d[i - 1] - r * p->d[i];
        }

        p->d[0] = -r * p->d[0];

        deg++;
    }

    return p;
}