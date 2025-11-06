#pragma once
#include <photospline/splinetable.h>
#include <phys-services/I3Calculator.h>
#include "autodiff.h"

namespace phys_tools {
namespace autodiff {

//-----------------------------------------------------------------------------

template <typename T>
double raw_value(const T &x) {
    return x.value();
}

// Overload for plain double:
inline double raw_value(const double &x) {
    return x;
}

//-----------------------------------------------------------------------------

template <typename T>

T DistanceAlongTrackAD(const T &x, const T &y, const T &z, const T &t,
                            const T &zenith, const T &azimuth,
                            const T &omX, const T &omY, const T &omZ)
{
        T dx = omX - x;
        T dy = omY - y;
        T dz = omZ - z;

        T cphi = cos(azimuth);
        T sphi = sin(azimuth);
        T dx1 = cphi*dx + sphi*dy;
        T dz1 = dz;

        T cth = cos(zenith);
        T sth = sin(zenith);
        T dz2 = sth * dx1 + cth * dz1;

	dz2 *= -1; 

        return dz2;
}

//-----------------------------------------------------------------------------

template <typename T>

void ClosestApproachCalcAD(const T &x, const T &y, const T &z,   //input
			   const T &t,                           //input
                           const T &zenith, const T &azimuth,    //input
                           const I3Position &position,           //input
                           T &omX, T &omY, T &omZ,               //output
                           T &apdist_inf)                        //output
{

        T e_x = -sin(zenith) * cos(azimuth);
        T e_y = -sin(zenith) * sin(azimuth);
        T e_z = -cos(zenith);

        T h_x = T(position.GetX()) - x;
        T h_y = T(position.GetY()) - y;
        T h_z = T(position.GetZ()) - z;

        T s = e_x * h_x + e_y * h_y + e_z * h_z;

	T cx = x + s * e_x;
	T cy = y + s * e_y;
	T cz = z + s * e_z;

	omX = cx;
	omY = cy;
	omZ = cz;

	T dx = T(position.GetX()) - cx;
	T dy = T(position.GetY()) - cy;
	T dz = T(position.GetZ()) - cz;

	apdist_inf = sqrt(dx*dx + dy*dy + dz*dz);

        return;
}

//-----------------------------------------------------------------------------


//Computes both the value and gradient of a photospline lookup
//N must match dimensions of FD (FD<6>)

template <unsigned N, typename T>
FD<N,T> splineDuplex(const FD<N,T>& dt, const FD<N,T>& dist,
		     const photospline::splinetable<>& table)
{

	using FDt = FD<N,T>;

	double x0 = raw_value(dt);
	double r0 = raw_value(dist);
	double coords[2] = {x0,r0};
	
	int centers[2];
	bool ok = table.searchcenters(coords, centers);
	if (!ok) {
		return FDt(0.0);
	}
	double evaluates[3];

	table.ndsplineeval_gradient(coords, centers, evaluates);	

	double v0    = evaluates[0];
	double dv_dt = evaluates[1];
	double dv_dr = evaluates[2];

	FDt out(v0);
	for (unsigned i = 0; i < N; ++i){
		T dval_dseed = static_cast<T>(dv_dt) * dt.derivative(i)
                             + static_cast<T>(dv_dr) * dist.derivative(i);

		out.setDerivative(i, dval_dseed);
	}
	return out;
}

//-----------------------------------------------------------------------------

template <typename T> 
void CherenkovCalcAD(const T &x, const T &y, const T &z,  //input
		     const T &t,                          //input
		     const T &zenith, const T &azimuth,   //input
		     const I3Position &position,          //input
		     T &chtime,                           //output
		     T &chdist,                           //output
		     double IndexRefG,                    //input
		     double IndexRefP)                    //input
{

	T apdist;            //output
	
	double changle_d = std::acos(1/IndexRefP); // calculate Cherenkov angle
	T changle = T(changle_d);

	T omX, omY, omZ;
	ClosestApproachCalcAD<T>(x, y, z, t, zenith, azimuth, position, omX, omY, omZ, apdist);

	T s = DistanceAlongTrackAD<T>(x, y, z, t, zenith, azimuth, omX, omY, omZ);

	// distance between track position and closest approach position

	chdist = apdist/sin(changle); //distance between cherenkov position and OM
	T a = s - apdist/tan(changle); //distance between track position and cherenkov position
	chtime = (a + chdist*T(IndexRefG))/T(I3Constants::c); //time between track position and OM
	return;
}


	     
}
}
