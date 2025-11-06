import numpy, photospline

d = numpy.loadtxt('residual_time_data_1000_files_sim0004_pmtresponse_nonoise_pulses.csv',skiprows=1,delimiter=',')
d = d[d[:,0] > -8]

h = numpy.histogramdd(d, bins=[numpy.linspace(-20, 1000, 1500), numpy.linspace(0, 300, 3000), numpy.logspace(1, 7, 8)])

tcenter = (h[1][0][:-1] + h[1][0][1:])/2
rcenter = (h[1][1][:-1] + h[1][1][1:])/2

h_no_energy = numpy.sum(h[0], axis=2)
amplitudes = numpy.sum(h_no_energy, axis=0)

pdfs = h_no_energy / amplitudes
pdfs[~numpy.isfinite(pdfs)] = 0
cdfs = numpy.cumsum(pdfs, axis=0)

errs = numpy.sqrt(h_no_energy)

#knots = [numpy.append(numpy.linspace(-10, 12, 40), numpy.logspace(1.3, 3.5, 80)), numpy.append(numpy.linspace(0, 50, 100), numpy.linspace(53, 300, 50))]
knots = [numpy.append(numpy.linspace(-20, 20, 50), numpy.logspace(1.5, 3.5, 80)), numpy.append(numpy.linspace(0, 50, 100), numpy.linspace(53, 300, 50))]
w = errs**-2
w[~numpy.isfinite(w)] = numpy.nanmin(w)
#pdfs[pdfs < 1e-8] = 1e-8

spline = photospline.glam_fit(
    *photospline.ndsparse.from_data(
        #numpy.log(pdfs), w),
        pdfs, w),
    coordinates = [tcenter, rcenter],
    knots = knots,
    order = [4,3],
    smoothing = [1.e-4, 1.e-8],
    penaltyOrder = [3,2],
    #monodim = 0,
    verbose = True
)

spline.write("water.fits")

t = numpy.linspace(-20,300,2000)
pylab.plot(t,(spline.evaluate_simple([t, 10.05])))
pylab.plot(tcenter,pdfs[:,100])

pylab.figure()
pylab.plot(t, spline.evaluate_simple([t, 25.1]))
pylab.plot(tcenter,pdfs[:,250])

pylab.figure()
pylab.plot(tcenter,(spline.evaluate_simple([tcenter, 10.05]) - pdfs[:,100])/numpy.max(pdfs[:,100]))
pylab.plot(tcenter,(spline.evaluate_simple([tcenter, 20.05]) - pdfs[:,200])/numpy.max(pdfs[:,200]))

pvalues = []
for photon in d[:300000]:
	if photon[0] > t[-1]:
		continue
	pdf = spline.evaluate_simple([t, photon[1]])
	cdf = numpy.sum(pdf[numpy.searchsorted(t, photon[0]):])/numpy.sum(pdf)
	pvalues.append(cdf)
pylab.figure()
pylab.hist(pvalues, bins=numpy.linspace(0,1,500))
