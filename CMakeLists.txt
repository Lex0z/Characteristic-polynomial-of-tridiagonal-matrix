cmake_minimum_required(VERSION 3.5)
project(Characteristic_polynom C)

set(CMAKE_C_STANDARD 11)

add_executable(Characteristic_polynom main.c
        Matrixs.c
        Matrixs.h
        QR.h
        QR.c
        Polynoms.c
        Polynoms.h
        MemoryManager.c
        MemoryManager.h
)

target_compile_definitions(${PROJECT_NAME} PRIVATE
        PROJECT_ROOT_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
)