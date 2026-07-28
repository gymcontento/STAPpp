PROJECT(stap++)

cmake_minimum_required(VERSION 3.5)
set (CMAKE_CXX_STANDARD 11)

OPTION(STAP++_DEBUG "Output detailed results for debugging." OFF)
IF(STAP++_DEBUG)
   ADD_DEFINITIONS(-D_DEBUG_)
ENDIF()

OPTION(STAP++_TEST "Output test infomation to validate." OFF)
IF(STAP++_TEST)
    ADD_DEFINITIONS(-D_TEST_)
ENDIF()

OPTION(STAP++_POST "Output postprocess info at running" OFF)
IF(STAP++_POST)
    ADD_DEFINITIONS(-D_POST_)
ENDIF()

OPTION(USE_NONLINEAR_SOLVER "Use nonlinear elasto-plastic solver (Newton-Raphson). Default: OFF (linear elastic)" OFF)
IF(USE_NONLINEAR_SOLVER)
    ADD_DEFINITIONS(-DUSE_NONLINEAR_SOLVER)
ENDIF()

OPTION(USE_CONTINUUM_TANGENT "Use continuum (continuous) tangent stiffness instead of consistent (algorithmic) tangent. Default: OFF (consistent tangent)" OFF)
IF(USE_CONTINUUM_TANGENT)
    ADD_DEFINITIONS(-DUSE_CONTINUUM_TANGENT)
ENDIF()

INCLUDE_DIRECTORIES(h)

AUX_SOURCE_DIRECTORY(cpp SRC)
FILE(GLOB_RECURSE HEAD h/*.h)

source_group(SOURCE\ FILES FILES ${SRC})
source_group(HEADER\ FILES FILES ${HEAD}) 

ADD_EXECUTABLE(stap++ ${SRC} ${HEAD})
