i3_project(mmsreco)

i3_add_library(mmsreco
	mmsreco.cxx

	USE_TOOLS boost python gsl photospline
	USE_PROJECTS serialization icetray dataclasses phys-services gulliver
)

