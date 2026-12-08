cmake_minimum_required(VERSION 3.20)
project(ppnd VERSION 0.2.0 LANGUAGES C)

add_library(ppnd ppnd.c)
target_include_directories(ppnd PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>")
