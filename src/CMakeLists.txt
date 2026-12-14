SET(ITEM_PREFIX "LIB")
SET(ITEM_NAME   "bem2d")

set(${ITEM_PREFIX}_SRC_${ITEM_NAME}
    ##... Common constants
    com/modCom.F90

    ##... Linear solver & special functions
    mathPack/zsweep.F90
    mathPack/eze1z.F90

    ##... Body geometry (Lewis form) & hydrostatics
    geometry/offset.F90

    ##... Boundary integral equation
    bem/sdsub.F90
    bem/sdcal.F90
    bem/solve.F90
    bem/kochin.F90

    ##... Hydrodynamic forces & motions
    hydro/force.F90
    hydro/motion.F90
    hydro/trcoef.F90
)

##... Compile
AutoCompile(
    IS_COMPILE_LIB      True
    IS_DYNAMIC_LIB      "${COMPILE_DYNAMIC_LIB}"
    INSTALL_NAME        "${${ITEM_PREFIX}_NAME_${ITEM_NAME}}"
    INSTALL_SRC         "${${ITEM_PREFIX}_SRC_${ITEM_NAME}}"
    INSTALL_PATH        "${${ITEM_PREFIX}_PATH_${ITEM_NAME}}"
    INSTALL_DEPEND      "${${ITEM_PREFIX}_DEPEND_${ITEM_NAME}}"
    INSTALL_EXTLIB      "${${ITEM_PREFIX}_EXTLIB_${ITEM_NAME}}"
    INSTALL_EXTINC      "${${ITEM_PREFIX}_EXTINC_${ITEM_NAME}}"
    INSTALL_EXTFLAG     "${${ITEM_PREFIX}_EXTFLAG_${ITEM_NAME}}"
)
