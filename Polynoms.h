//
// Created by Алексей on 02.12.2026.
//

#ifndef CHARACTERISTIC_POLYNOM_POLYNOMS_H
#define CHARACTERISTIC_POLYNOM_POLYNOMS_H

typedef struct Polynom {
    int n;
    double* d;
} Polynom;

Polynom* newPolynom(int n);
Polynom* createPolynom(int n, const double* d);
Polynom* copyPolynom(const Polynom* p);
void freePolynom(Polynom* p);
void printPolynom(const Polynom* p);

int addPolynom(const Polynom* p1, const Polynom* p2, Polynom* result);
int mulPolynom(const Polynom* p1, const Polynom* p2, Polynom* result);

Polynom* buildPolynomFromRoots(int n, const double* d);



#endif //CHARACTERISTIC_POLYNOM_POLYNOMS_H
