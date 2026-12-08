cmake_minimum_required(VERSION 3.20)
project(erfinv VERSION 0.2.0 LANGUAGES C)

add_library(erfinv erfinv.c)
target_include_directories(erfinv PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>")
