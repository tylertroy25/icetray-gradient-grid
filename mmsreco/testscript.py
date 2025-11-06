from icecube import icetray, dataio, dataclasses, phys_services
from icecube import gulliver, lilliput, gulliver_modules
from I3Tray import *
import sys

load('mmsreco')

t = I3Tray()
t.context['I3RandomService'] = phys_services.I3GSLRandomService(42)

t.Add('I3Reader', FilenameList=sys.argv[1:])

def mctruth(fr):
	fr['MCTruth'] = fr['MCMuon']
#t.Add(mctruth, Streams=[icetray.I3Frame.DAQ])

def dumptruth(fr):
	fr['MCTruth'].fit_status = fr['MCTruth'].OK
	#print(fr['PMTResponseQTot'].value, fr['MCTruth'].dir.zenith, fr['MCTruth'].dir.azimuth)
t.Add(dumptruth)

pulses='PMTResponse_clean'
seed='MCTruth'
#seed='LLHFit_PMTResponse_15'

t.AddService('I3BasicSeedServiceFactory', 'seed', FirstGuess=seed)
t.AddService('I3GSLSimplexFactory', 'minimizeit', Tolerance=.01, SimplexTolerance=.01, MaxIterations=50000)
t.AddService('I3SimpleParametrizationFactory', 'simpleparam', StepX=10*I3Units.m, StepY=10*I3Units.m, StepZ=10*I3Units.m, StepT=10*I3Units.ns, StepZenith=0.3*I3Units.deg, StepAzimuth=0.3*I3Units.deg)#, BoundsZenith=[0, 180*I3Units.degree], BoundsAzimuth=[0, 360*I3Units.degree])
t.AddService('MMSLikelihoodFactory', 'mms', InputPulses=pulses, SplineTablePath="/home/nwhitehorn/projects/ponereco/water.fits", ExpectNoise=True)
t.AddModule('I3SimpleFitter', 'LLHFit', SeedService='seed', Parametrization='simpleparam', LogLikelihood='mms', Minimizer='minimizeit', If=lambda frame: pulses in frame and seed in frame, OutputName='LLHFit')
#t.AddModule('I3IterativeFitter', 'LLHFit', SeedService='seed', Parametrization='simpleparam', LogLikelihood='mms', Minimizer='minimizeit', If=lambda frame: pulses in frame and seed in frame, RandomService="SOBOL", NIterations=10, OutputName='LLHFit')

def arcdist(p1, p2):
        from math import sin, acos, cos, pi, asin
        return 2*asin((sin((p1.dir.zenith/I3Units.rad - p2.dir.zenith/I3Units.rad)/2)**2 + cos(p1.dir.zenith/I3Units.rad - pi/2)*cos(p2.dir.zenith/I3Units.rad - pi/2)*sin((p1.dir.azimuth - p2.dir.azimuth)/2)**2)**0.5)

def tabinfo(fr):
	if 'LLHFit' not in fr:
		return
	print(fr['PMTResponseQTot'].value, fr['MCTruth'].dir.zenith, fr['MCTruth'].dir.azimuth, arcdist(fr['MCTruth'], fr['linefit'])/I3Units.deg, arcdist(fr['MCTruth'], fr[seed])/I3Units.deg, arcdist(fr['MCTruth'], fr['LLHFit'])/I3Units.deg)
t.Add(tabinfo)

t.Add('I3Writer', Filename='out.i3')

t.Execute()

