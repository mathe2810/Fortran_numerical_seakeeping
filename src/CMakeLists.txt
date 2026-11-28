SET(ITEM_PREFIX "LIB")
SET(ITEM_NAME   "bem2d")

set(${ITEM_PREFIX}_SRC_${ITEM_NAME}
    ##... Linear solver & special functions
    mathPack/zsweep.for
    mathPack/eze1z.for

    ##... Body geometry (Lewis form) & hydrostatics
    geometry/offset.for

    ##... Boundary integral equation
    bem/sdsub.for
    bem/sdcal.for
    bem/solve.for
    bem/kochin.for

    ##... Hydrodynamic forces & motions
    hydro/force.for
    hydro/motion.for
    hydro/trcoef.for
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
