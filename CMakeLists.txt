cmake_minimum_required(VERSION 3.20)
project(erfinv VERSION 0.2.0 LANGUAGES C)

add_subdirectory(ppnd)
add_subdirectory(erfinv)

option(ERFINV_BUILD_TESTS "Build the C++ tests" OFF)
if(ERFINV_BUILD_TESTS)
    enable_language(CXX)
    enable_testing()
    add_subdirectory(test)
endif()

option(ERFINV_BUILD_VERIFICATION "Build numerical verification tools" OFF)
if(ERFINV_BUILD_VERIFICATION)
    add_subdirectory(verification/ppnd_f32)
endif()
