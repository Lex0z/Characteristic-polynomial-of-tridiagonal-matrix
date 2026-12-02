//
// Created by Алексей on 02.12.2026.
//

#include "Polynoms.h"

#include <stdio.h>
#include <stdlib.h>

Polynom* NewPolynom(const int n) {
    Polynom* p = (Polynom*)malloc(sizeof(Polynom));
    double* d = (double*)calloc(n+1, sizeof(double));
    if (d == NULL || p == NULL) {
        if (d != NULL) free(d);
        if (p != NULL) free(p);
        return NULL;
    }
    p->n = n;
    p->d = d;

    return p;
}

Polynom* CreatePolynom(const int n, const double* d) {
    if (d == NULL) return NULL;
    Polynom* p = (Polynom*)malloc(sizeof(Polynom));
    double* c = (double*)malloc(sizeof(double) * n+1);
    if (p == NULL || c == NULL) {
        if (d != NULL) free(c);
        if (p != NULL) free(p);
        return NULL;
    }
    p->n = n;
    p->d = c;
    for (int i = 0; i < n+1; i++) {
        p->d[i] = c[i];
    }
    return p;
}

Polynom* CopyPolynom(const Polynom* p) {
    if (p == NULL) return NULL;
    Polynom* q = (Polynom*)malloc(sizeof(Polynom));
    double* d = (double*)malloc(sizeof(double) * (p->n)+1);
    if (q == NULL || d == NULL) {
        if (d != NULL) free(d);
        if (q != NULL) free(q);
        return NULL;
    }
    q->n = p->n;
    for (int i = 0; i < (p->n)+1; i++) {
        q->d[i] = p->d[i];
    }
    return q;
}

Polynom* AddPolynom(const Polynom* p1, const Polynom* p2) {
    if (p1 == NULL || p2 == NULL || p1->d == NULL || p2->d == NULL) return NULL;
    int n = p1->n;
    Polynom* q = NewPolynom(n);
    if (q == NULL) return NULL;

    for (int i = 0; i < n+1; i++) {
        q->d[i] = p1->d[i] + p2->d[i];
    }
    return q;
}

Polynom* MulPolynom(const Polynom* p1, const Polynom* p2) {
    if (p1 == NULL || p2 == NULL || p1->d == NULL || p2->d == NULL) { return  NULL; }
    int n1 = p1->n;
    int n2 = p2->n;
    Polynom* q = NewPolynom(n1+n2);
    if (q == NULL) { return NULL; }
    for (int i = 0; i < n1+1; i++) {
        for (int j = 0; j < n2+1; j++) {
            q->d[i+j] = p1->d[i] * p2->d[j];
        }
    }
    return q;
}

void FreePolynom(Polynom* p) {
    if (p!=NULL) {
        free(p->d);
        free(p);
    }
}

void PrintPolynom(const Polynom* p) {
    if (p == NULL) return;
    int n = p->n;
    printf("Polynomial power of %d:\n", n);
    for (int i = 0; i < n+1; i++) {
        printf("%.2e ", p->d[i]);
    }
    printf("\n");
}