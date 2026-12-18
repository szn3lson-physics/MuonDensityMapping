# Additional clean files
cmake_minimum_required(VERSION 3.16)

if("${CONFIG}" STREQUAL "" OR "${CONFIG}" STREQUAL "Debug")
  file(REMOVE_RECURSE
  "CMakeFiles/DetectorApp_autogen.dir/AutogenUsed.txt"
  "CMakeFiles/DetectorApp_autogen.dir/ParseCache.txt"
  "DetectorApp_autogen"
  )
endif()
