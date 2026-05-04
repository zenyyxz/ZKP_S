cmake_minimum_required(VERSION 3.14)
project(groth16_from_scratch CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Enable warnings
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -Wpedantic -O3")

include_directories(src)

# Core library
add_library(zkp_core
    src/bigint.cpp
    src/fp.cpp
    src/fp2.cpp
    src/g1.cpp
    src/g2.cpp
    src/fft.cpp
    src/pairing.cpp
    src/qap.cpp
    src/groth16.cpp
)

# Testing
enable_testing()

add_executable(test_bigint tests/test_bigint.cpp)
target_link_libraries(test_bigint zkp_core)
add_test(NAME BigIntTest COMMAND test_bigint)

add_executable(test_fp tests/test_fp.cpp)
target_link_libraries(test_fp zkp_core)
add_test(NAME FpTest COMMAND test_fp)

add_executable(test_curves tests/test_curves.cpp)
target_link_libraries(test_curves zkp_core)
add_test(NAME CurveTest COMMAND test_curves)

add_executable(test_fft tests/test_fft.cpp)
target_link_libraries(test_fft zkp_core)
add_test(NAME FFTTest COMMAND test_fft)

add_executable(test_groth16 tests/test_groth16.cpp)
target_link_libraries(test_groth16 zkp_core)
add_test(NAME Groth16Test COMMAND test_groth16)

add_executable(test_mimc tests/test_mimc.cpp)
target_link_libraries(test_mimc zkp_core)
add_test(NAME MiMCTest COMMAND test_mimc)

add_executable(test_pairing tests/test_pairing.cpp)
target_link_libraries(test_pairing zkp_core)
add_test(NAME PairingTest COMMAND test_pairing)

add_executable(test_serialization tests/test_serialization.cpp)
target_link_libraries(test_serialization zkp_core)
add_test(NAME SerializationTest COMMAND test_serialization)
