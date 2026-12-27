# The wire types (Structures/Tools/wire_types/wire_types.py): a table of bare conductors from the
# manufacturer's catalogs and the conductors.<line>.* keys it writes. Tests/CTestList.cmake includes
# this file when ERF_ENABLE_STRUCTURES is ON. The tests are Python only (standard library) and run no
# ERF executable, hence the "unit" label. The model's own rating is held to the same table by the
# unit tests WireTypes.* (Structures/Tests/Unit/ERF_GTestWireTypes.cpp).
#   WireTypes_Ampacity  the keys as written give the catalogs' printed ampacities at 75 C, and at
#                       200 C for ACSS, through the IEEE 738-2023 balance written out in the test
#   WireTypes_Sources   Drake against IEEE Std 738-2023 4.6; the 21 ACSR, AAC and AAAC sizes against
#                       USDA RUS Bulletin 1724E-200, Appendix B; stiffness and expansion against the
#                       Bureau of Reclamation Transmission Line Design Manual
#   WireTypes_Table     the masses, areas, diameters and resistances of every row agree with each
#                       other; a damaged table is refused
#   WireTypes_Refused   every request out of range stops the tool, named; a stiffness or expansion
#                       that no source gives is left out
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
  foreach(_wt_class Ampacity Sources Table Refused)
    add_test(NAME WireTypes_${_wt_class}
             COMMAND "${Python3_EXECUTABLE}" -I
                     "${PROJECT_SOURCE_DIR}/Structures/Tools/wire_types/tests/test_wire_types.py"
                     ${_wt_class})
    set_tests_properties(WireTypes_${_wt_class}
        PROPERTIES
        TIMEOUT 60
        PROCESSORS 1
        LABELS "unit;conductors;thermal")
  endforeach()
else()
  message(STATUS "WireTypes_* need Python 3 and are not registered")
endif()
