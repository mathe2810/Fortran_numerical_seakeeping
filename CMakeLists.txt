## -------------------------------------------------------------------------- ##
#
#   Project: Fortran Numerical Seakeeping
#
#   Description:
#       2D radiation and diffraction problems of a floating body
#       by boundary integral equation method (frequency domain)
#
#   Author:
#       Matheo
#
#   Build structure based on the course project template
#       (Numerical Seakeeping Analysis, Y.-M. CHOI, Pusan National University)
#
## -------------------------------------------------------------------------- ##

## Default Settings --------------------------------------------------------- ##

##... Set the minimum version of cmake
cmake_minimum_required(VERSION 3.6 FATAL_ERROR)

##... CMake Project Name
project(FortranNumericalSeakeeping)

##... Set Default Fortran Compiler & Enable the Fortran Compilation Environment
enable_language(Fortran)
if (NOT DEFINED CMAKE_Fortran_COMPILER)
    set(CMAKE_Fortran_COMPILER gfortran)
endif()

## CMake Configuration ------------------------------------------------------ ##

##... Load Default CMake Configuration
include( config/config.cmake )

##... Set Fortran Compiler Flags
include( config/fortranFlag.cmake )

##... Auto Compilation Functions
include( config/Func_AutoCompile.cmake )

## Print CMake Project Information ------------------------------------------ ##
message("")
message("${BoldYellow}Project: ${BoldWhite}${CMAKE_PROJECT_NAME}")
message("")
message("  - ${Green}Project Path      ${White}: ${PROJECT_COMPILE_PATH} ${Green}")
message("  - ${Green}GIT_BRANCH        ${White}: ${GIT_BRANCH} ${Green}")
message("  - ${Green}GIT_COMMIT_HASH   ${White}: ${GIT_COMMIT_HASH} ${Green}")
message("")
message("  - ${Green}Lib. Install Path ${White}: ${CMAKE_LIBRARY_OUTPUT_DIRECTORY} ${Green}")
message("  - ${Green}Exe. Install Path ${White}: ${CMAKE_RUNTIME_OUTPUT_DIRECTORY} ${Green}")
message("")

if( ${FORTRAN_COMPILE_MODE} STREQUAL "Release" )
message("  - ${Green}Compilation Mode  ${White}: Release ${Green}")
elseif( ${FORTRAN_COMPILE_MODE} STREQUAL "Debug" )
message("  - ${Green}Compilation Mode  ${White}: Debug ${Green}")
endif()

message("${Green}")
if ("${CMAKE_Fortran_COMPILER_ID}" MATCHES "Intel")
message("  - ${Green}Fortran Compiler  ${White}: Intel Fortran ${Green}")
elseif("${CMAKE_Fortran_COMPILER_ID}" MATCHES "GNU")
message("  - ${Green}Fortran Compiler  ${White}: GNU Fortran ${Green}")
endif()
message("  - ${Green}Global Flag       ${White}: ${CMAKE_Fortran_FLAGS} ${Green}")
message("${ColourReset}")

## Compile Library ---------------------------------------------------------- ##

##... Static library (lib/libbem2d.a)
set(COMPILE_DYNAMIC_LIB False)

#... Library
set(LIB_NAME_bem2d bem2d)
add_subdirectory(src)

## Compile Applications ----------------------------------------------------- ##

#... Application
set(APP_NAME_appBEM2D appBEM2D)
set(APP_DEPEND_appBEM2D bem2d)
add_subdirectory(applications/appBEM2D)
