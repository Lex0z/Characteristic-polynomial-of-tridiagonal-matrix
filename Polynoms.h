//
// Created by Алексей on 02.12.2026.
//

#ifndef CHARACTERISTIC_POLYNOM_POLYNOMS_H
#define CHARACTERISTIC_POLYNOM_POLYNOMS_H

typedef struct Polynom {
    int n;
    double* d;
} Polynom;

Polynom* NewPolynom(int n);
Polynom* CreatePolynom(int n, const double* d);
Polynom* CopyPolynom(const Polynom* p);
void FreePolynom(Polynom* p);
void PrintPolynom(const Polynom* p);

Polynom* AddPolynom(const Polynom* p1, const Polynom* p2);
Polynom* MulPolynom(const Polynom* p1, const Polynom* p2);


#endif //CHARACTERISTIC_POLYNOM_POLYNOMS_H
