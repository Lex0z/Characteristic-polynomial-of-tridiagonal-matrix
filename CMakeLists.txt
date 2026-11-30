cmake_minimum_required(VERSION 3.2)
project(Characteristic_polynom C)

set(CMAKE_C_STANDARD 11)

add_executable(Characteristic_polynom main.c
        Matrixs.c
        Matrixs.h
        QR.c
        QR.h)
