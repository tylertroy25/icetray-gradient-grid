#include <icetray/I3ConditionalModule.h>
#include <icetray/I3ServiceBase.h>
#include <icetray/I3SingleServiceFactory.h>

#include <dataclasses/I3DOMFunctions.h>
#include <dataclasses/I3Double.h>
#include <icetray/I3Units.h>
#include <dataclasses/geometry/I3Geometry.h>
#include <dataclasses/calibration/I3Calibration.h>
#include <dataclasses/calibration/I3DOMCalibration.h>
#include <dataclasses/physics/I3RecoPulse.h>
#include <dataclasses/physics/I3Waveform.h>
#include <dataclasses/status/I3DetectorStatus.h>
#include <dataclasses/status/I3DOMStatus.h>
#include <dataclasses/physics/I3Particle.h>

#include <phys-services/I3Calculator.h>
#include <phys-services/I3RandomService.h>

#include <gulliver/I3EventLogLikelihoodBase.h>
#include <gulliver/I3EventHypothesis.h>

#include <photospline/splinetable.h>

#include <chrono>
#include <limits>
#include <iostream>

#include "autodiff.h"
#include "autodiff_prim.h"

class MMSLikelihood : public I3EventLogLikelihoodBase, public
    I3ServiceBase
{
	public:
		MMSLikelihood(const I3Context &ctx);

                void Configure();
		void SetEvent(const I3Frame &);
		void SetGeometry(const I3Geometry &geo) {};
		double GetLogLikelihood(const I3EventHypothesis &);
		unsigned int GetMultiplicity();

		virtual const std::string GetName() const {
			return I3ServiceBase::GetName();
		}

    		template <typename T>
    		T FastLikelihoodT(const I3EventHypothesis &hypo,
				  const T &x, const T &y, const T &z, const T &t,
				  const T &zenith, const T &azimuth) const;
		
		double FastLikelihood(const I3EventHypothesis &);
		double GetLogLikelihoodWithGradient(const I3EventHypothesis &hypo,
						    I3EventHypothesis &gradient, double weight);
		bool HasGradient();
	private:
		photospline::splinetable<> spline_table_;
		std::string pulses_name_;
		bool noise_;
		I3RecoPulseSeriesMapConstPtr pulses_;
		I3GeometryConstPtr geo_;
};

typedef I3SingleServiceFactory<MMSLikelihood, I3EventLogLikelihoodBase>
    MMSLikelihoodFactory;
I3_SERVICE_FACTORY(MMSLikelihoodFactory);

MMSLikelihood::MMSLikelihood(const I3Context &ctx) : I3ServiceBase(ctx)
{
	AddParameter("SplineTablePath", "Path to spline table", "");
	AddParameter("InputPulses", "Pulses to use", "InIcePulses");
	AddParameter("ExpectNoise", "If true, expect noise hits", false);
	AddParameter("ConvolutionWidth", "If non-zero, convolve timing distribution with (approximately) a Gaussian of the given width", 0);
}

void
MMSLikelihood::Configure()
{
	GetParameter("InputPulses", pulses_name_);
	GetParameter("ExpectNoise", noise_);

	std::string spline_path;
	GetParameter("SplineTablePath", spline_path);
	spline_table_.read_fits(spline_path);

	double convolution;
	GetParameter("ConvolutionWidth", convolution);
	if (convolution > 0) {
		// Use a triangular approximation to a Gaussian
		double knots[3] = {-2.*convolution, 0., 2.*convolution};
		spline_table_.convolve(0, knots, 3);	
	}
}

void
MMSLikelihood::SetEvent(const I3Frame &fr)
{
	pulses_ = fr.Get<I3RecoPulseSeriesMapConstPtr>(pulses_name_);
	i3_assert(pulses_);
	geo_ = fr.Get<I3GeometryConstPtr>();
}

double
MMSLikelihood::FastLikelihood(const I3EventHypothesis &hypo)
{
	const I3Particle& part = *hypo.particle;
	double tw = 6.0 * I3Units::microsecond; // time
	double r_noise = 1.e-2 / I3Units::microsecond; // charge per time
	double qb_expec = tw * r_noise; // charge
	
	double llh = 0;
	for(const auto& p : *pulses_){
		OMKey om=p.first;
		auto geo_it = geo_->omgeo.find(om);
		if(geo_it==geo_->omgeo.end())
			log_fatal_stream(om << " not found in geometry");
		
		double qdom = 0;
		for(const auto& pulse : p.second)
			qdom += pulse.GetCharge();
		if(qdom==0)
			continue;
		
		I3Position cherenkov_emission_point;
		double t_direct=0, dist=0, arrival_ang=0;
		I3Calculator::CherenkovCalc(part,
		    geo_it->second.position, cherenkov_emission_point,
		    t_direct, dist, arrival_ang,
		    1.35557, 1.34 /* fiducial group and phase n */);
		t_direct += part.GetTime(); // Cherenkov time not absolute

		for(const auto& pulse : p.second){
			double splinecoords[2] = {pulse.GetTime() - t_direct, dist};
			double pdf = spline_table_(splinecoords);
			if (pdf < 0)
				pdf = 0;
						
			if (!noise_) {
				llh += log(pdf + 1e-130);
				continue;
			}
			if (qdom < qb_expec){
				llh += log(1/tw); // Ps = 0, Pb = 1
			} 
			else {
				// qtot = qb + qs ~ qseen
				llh += log((1 - qb_expec/qdom)*pdf + qb_expec/(qdom * tw));
			}

		}
	}
	if(std::isnan(llh))
		log_fatal("NaN LLH");
	return llh;
}

template <typename T>
T MMSLikelihood::FastLikelihoodT(const I3EventHypothesis &hypo,
				 const T &x, const T &y, const T &z,
				 const T &t,
				 const T &zenith, const T & azimuth) const {

	using namespace phys_tools::autodiff;
	const I3Particle &part = *hypo.particle;

	T tw = T(6.0 * I3Units::microsecond); // time
	T r_noise = T(1.e-2 / I3Units::microsecond); // charge per time
	T qb_expec = tw * r_noise; // charge

	T llh = T(0);
	
	for(const auto& p : *pulses_){
                OMKey om=p.first;
                auto geo_it = geo_->omgeo.find(om);
                if(geo_it==geo_->omgeo.end())
                        log_fatal_stream(om << " not found in geometry");

                double qdom = 0;
                for(const auto& pulse : p.second)
                        qdom += pulse.GetCharge();
                if(qdom==0)
                        continue;

		T t_direct, dist;
		CherenkovCalcAD<T>(x,y,z,t,zenith,azimuth, geo_it->second.position, 
					    t_direct, dist,
					    1.35557, 1.34 /* fiducial group and phase n */);
		
		t_direct += t;
		

        	const auto &domPos = geo_->omgeo.at(p.first).position;

		for(const auto& pulse : p.second){
			T dt = T(pulse.GetTime()) - t_direct;

			T pdf = phys_tools::autodiff::splineDuplex<6>(
                                     dt, dist, spline_table_);
			if (pdf < T(0)) {
				pdf = T(0);
			}

			if (!noise_) {
                		llh += log(pdf + T(1e-130));
            		}

            		else {
               
                		if (qdom < qb_expec.value()) {
                    			llh += log(T(1.0)/tw);
                		}
                		else {
                    		T term1 = (T(1.0) - qb_expec/T(qdom)) * pdf;
                    		T term2 = qb_expec / (T(qdom) * tw);
                    		llh += log(term1 + term2);
                		}
			}
			
		}
	}

	return llh;
}

double
MMSLikelihood::GetLogLikelihoodWithGradient(const I3EventHypothesis &hypo, 
					    I3EventHypothesis &gradient, double weight=1.0) {

// This function gets (as the name implies) both the log likelihood and the gradient at a point
// The gradient is in the form (x, y, z, time, zenith, azimuth)
// We get the gradient by using Automatic Differentiation (see link below)
// http://blog.sigfpe.com/2005/07/automatic-differentiation.html

	using ADF = phys_tools::autodiff::FD<6,double>;

	ADF ad_x(hypo.particle->GetPos().GetX(),0);
	ADF ad_y(hypo.particle->GetPos().GetY(),1);
	ADF ad_z(hypo.particle->GetPos().GetZ(),2);
	ADF ad_t(hypo.particle->GetTime(),3);
	ADF ad_zenith(hypo.particle->GetDir().GetZenith(),4);
	ADF ad_azimuth(hypo.particle->GetDir().GetAzimuth(),5);

	auto ad_llh = FastLikelihoodT<ADF>(hypo, ad_x, ad_y, ad_z, ad_t, ad_zenith, ad_azimuth);

	double llh = ad_llh.value();

	I3Position gp = gradient.particle->GetPos();
	gp.SetX(gp.GetX() + weight * ad_llh.derivative(0));
	gp.SetY(gp.GetY() + weight * ad_llh.derivative(1));
	gp.SetZ(gp.GetZ() + weight * ad_llh.derivative(2));
	gradient.particle->SetPos(gp);

	double gt = gradient.particle->GetTime();
	gradient.particle->SetTime(gt + weight * ad_llh.derivative(3));

	I3Direction gd = gradient.particle->GetDir();
	double newZen = gd.GetZenith() + weight * ad_llh.derivative(4);
	double newAzi = gd.GetAzimuth() + weight * ad_llh.derivative(5);
	gradient.particle->SetDir(I3Direction(newZen, newAzi));
	
	return weight * llh;
}

bool 
MMSLikelihood::HasGradient() { 
	return true; 
}


double
MMSLikelihood::GetLogLikelihood(const I3EventHypothesis &hypo)
{
    	return FastLikelihood(hypo);
	
	std::chrono::high_resolution_clock::time_point t0,t1;
	t0=std::chrono::high_resolution_clock::now();
	const I3Particle &part = *hypo.particle;
	double qtot = 0, scale = 0;
	double tw = 6.0 * I3Units::microsecond; // time
	double r_noise = 1.e-2 / I3Units::microsecond; // charge per time
	double qb_expec = tw * r_noise; // charge

	struct omtab {
		double dist;
		double t_direct;
		double arrival_ang;
		double scalefac;
		double qseen;
	};
	std::map<OMKey, omtab> omtable;

	for (auto g : geo_->omgeo) {
		omtab t;
		I3Position cherenkov_emission_point;
		I3Calculator::CherenkovCalc(part,
		    g.second.position, cherenkov_emission_point,
		    t.t_direct, t.dist, t.arrival_ang,
		    1.35557, 1.34 /* fiducial group and phase n */);
		t.t_direct += part.GetTime(); // Cherenkov time not absolute
		t.scalefac = exp(-t.dist/25*I3Units::m)/t.dist;
		t.qseen = 0;
		scale += t.scalefac;
		omtable[g.first] = t;
	}

	for (auto s : *pulses_) {
		double qdom = 0;
		for (auto p : s.second) {
			qdom += p.GetCharge();
			qtot += p.GetCharge();
		}
		omtable[s.first].qseen = qdom;
	}
	scale = qtot / scale;

	double llh = 0;
	for (auto om : omtable) {
		//double expec = om.second.scalefac * scale;
		//if (noise_)
		//	expec += qb_expec;
		//llh += om.second.qseen * log(expec) - expec;
		if (om.second.qseen == 0)
			continue;

		double ctime = om.second.t_direct;
		for (auto p : pulses_->find(om.first)->second) {
			double splinecoords[2] = {p.GetTime() - ctime,
			    om.second.dist};
			double pdf = spline_table_(splinecoords);
			if (pdf < 0)
				pdf = 0;

			if (!noise_) {
				llh += log(pdf + 1e-130);
				continue;
			}

			if (om.second.qseen < qb_expec){
				llh += log(1/tw); // Ps = 0, Pb = 1
			} else {
				// qtot = qb + qs ~ qseen
				llh += log((1 - qb_expec/om.second.qseen)*pdf +
				    qb_expec/(om.second.qseen * tw));
			}
		}
	}
	//std::cout << part ; //printing particle parameters
	//std::cout << llh ; // printing the value of the log likelihood
	t1=std::chrono::high_resolution_clock::now();
	double slowTime=std::chrono::duration_cast<std::chrono::duration<double>>(t1-t0).count();
	t0=std::chrono::high_resolution_clock::now();
	double fastLLH=FastLikelihood(hypo);
	t1=std::chrono::high_resolution_clock::now();
	double fastTime=std::chrono::duration_cast<std::chrono::duration<double>>(t1-t0).count();
	//std::cout << llh << ' ' << fastLLH << "   " << slowTime << ' ' << fastTime << "   " << slowTime/fastTime << '\n';
	if(std::abs(fastLLH-llh)/llh > 2*std::numeric_limits<double>::epsilon())
		log_fatal_stream("Difference: " << (fastLLH-llh) << ", relative difference " << (fastLLH-llh)/llh);
	return llh;
}

unsigned int
MMSLikelihood::GetMultiplicity()
{
	return 5000;
}
