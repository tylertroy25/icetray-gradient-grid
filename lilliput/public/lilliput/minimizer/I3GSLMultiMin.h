/**
 *  Copyright (C) 2010
 *  Claudio Kopper <claudio.kopper@nikhef.nl>
 *
 *  Redistribution and use in source and binary forms, with or without
 *  modification, are permitted provided that the following conditions
 *  are met:
 *  1. Redistributions of source code must retain the above copyright
 *     notice, this list of conditions and the following disclaimer.
 *  2. Redistributions in binary form must reproduce the above copyright
 *     notice, this list of conditions and the following disclaimer in the
 *     documentation and/or other materials provided with the distribution.
 *  
 *  THIS SOFTWARE IS PROVIDED BY THE AUTHOR AND CONTRIBUTORS ``AS IS'' AND
 *  ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 *  IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 *  ARE DISCLAIMED.  IN NO EVENT SHALL THE AUTHOR OR CONTRIBUTORS BE LIABLE
 *  FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 *  DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS
 *  OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
 *  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 *  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
 *  OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF
 *  SUCH DAMAGE.
 *  
 *  SPDX-License-Identifier: BSD-2-Clause
 *  
 */

/**
 * @file I3GSLMultiMin.h
 * @version $Revision$
 * @author Claudio Kopper <claudio.kopper@nikhef.nl>
 */

#ifndef I3GSLMultiMin_H_INCLUDED
#define I3GSLMultiMin_H_INCLUDED

// standard library stuff
#include <vector>
#include <string>
#include <algorithm>
#include "icetray/IcetrayFwd.h"
#include "icetray/I3ServiceBase.h"

// Gulliver stuff
#include "gulliver/I3MinimizerBase.h"
#include "gulliver/I3MinimizerResult.h"
#include "gulliver/I3FitParameterInitSpecs.h"

// gsl stuff
#include "gsl/gsl_multimin.h"
#include "gsl/gsl_version.h"


/**
 * @class I3GSLMultiMin
 * @brief A minimizer class which wraps the GSL multideminsional minimization
 * functionality. This one currently ONLY provides minimizers that need the
 * function gradient.
 */
class I3GSLMultiMin : public I3ServiceBase, public I3MinimizerBase 
{
private:
    I3GSLMultiMin();
    I3GSLMultiMin( const I3GSLMultiMin& );
    I3GSLMultiMin operator= (const I3GSLMultiMin& rhs);

    const std::string name_;

    /**
     * Parameter: MaxIterations: Maximum number of iterations (may be overridden by calling module)
     */
    unsigned int maxIterations_;

    /**
     * Parameter: InitialStepsize: initial step size
     */
    double initialStepsize_;

    /**
     * Parameter: LinesearchTolerance: linesearch tolerance
     */
    double linesearchTolerance_;

    /**
     * Parameter: GradnormTolerance: gradient normalization tolerance
     */
    double gradnormTolerance_;

    /**
     * Parameter: Algorithm: GSL multimin algorithm to use
     * (one of: "conjugate_fr", "conjugate_pr", "vector_bfgs",
     * "vector_bfgs2" or "steepest_descent").
     * see http://www.gnu.org/software/gsl/manual/html_node/Multimin-Algorithms-with-Derivatives.html
     */
    std::string algorithm_;

    const gsl_multimin_fdfminimizer_type *gslMinimizerType_;

public:
    /// constructor with full initialization (for unit tests)
    I3GSLMultiMin(std::string name, 
                  const unsigned int maxIterations,
                  const double initialStepsize,
                  const double linesearchTolerance,
                  const double gradnormTolerance,
                  const std::string &algorithm);

    /// constructor for service factory
    I3GSLMultiMin(const I3Context& context);

    /// destructor
    virtual ~I3GSLMultiMin();

    /// configuration
    void Configure();

    /// core method: minimizer a given function with given initial conditions
    I3MinimizerResult Minimize(I3GulliverBase &g,
                               const std::vector<I3FitParameterInitSpecs> &parspecs ) ;

    /// set tolerance (what is "tolerance" supposed to be anyway ?)
    virtual double GetTolerance() const {return linesearchTolerance_;}
    virtual void SetTolerance(double newtol) {linesearchTolerance_ = newtol;}

    virtual unsigned int GetMaxIterations() const {return maxIterations_;}
    virtual void SetMaxIterations(unsigned int newmaxi) {maxIterations_ = newmaxi;}

    virtual const std::string GetName() const
    {
        return I3ServiceBase::GetName();
    }

    // we use gradients, so make this known to gulliver
    virtual bool UsesGradient(){return true;}

    SET_LOGGER( "I3GSLMultiMin" );
};

#endif
