#
# $Id$
#
i3_project(gulliver
  PYTHON_DIR python
  DOCS_DIR resources/docs)

SET (LIB_${PROJECT_NAME}_TOOLS
  boost python
)

# optional numpy stuff
if(NUMPY_FOUND)
  LIST(APPEND LIB_${PROJECT_NAME}_TOOLS numpy)
  ADD_DEFINITIONS(-DUSE_NUMPY)
  colormsg(GREEN "+-- numpy support")
endif(NUMPY_FOUND)

IF (BOOSTNUMPY_FOUND)
  LIST (APPEND LIB_${PROJECT_NAME}_TOOLS boostnumpy)
  ADD_DEFINITIONS(-DUSE_NUMPY)
  COLORMSG (CYAN "+-- boost::numpy")
ENDIF (BOOSTNUMPY_FOUND)

i3_add_library(gulliver 
  private/gulliver/*.cxx private/gulliver/*/*.cxx

  USE_TOOLS boost

  USE_PROJECTS serialization icetray dataclasses tableio interfaces phys-services
)

i3_test_executable(test 
  private/test/main.cxx
  private/test/*.cxx
  USE_PROJECTS icetray gulliver
)
i3_test_scripts(resources/tests/*.py)

i3_add_pybindings(gulliver
  private/pybindings/I3LogLikelihoodFitParams.cxx
  private/pybindings/I3EventHypothesis.cxx
  private/pybindings/I3Gulliver.cxx
  private/pybindings/I3FitParameterInitSpecs.cxx
  private/pybindings/I3MinimizerResult.cxx
  private/pybindings/ServiceWrappers.cxx
  private/pybindings/module.cxx
  USE_TOOLS ${LIB_${PROJECT_NAME}_TOOLS}
  USE_PROJECTS gulliver icetray dataclasses phys-services serialization
  )

