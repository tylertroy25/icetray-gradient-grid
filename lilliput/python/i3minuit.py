from packaging import version
from numpy import isfinite, finfo
from icecube import icetray, gulliver

try:
    import iminuit
except ImportError:
    iminuit = None
IMINUIT_MAJOR_VERSION = version.parse(iminuit.__version__).release[0] if iminuit else 0

class IMinuitMinimizer(gulliver.I3Minimizer):
    """Wrapper for the iminuit minimization algorithm for use with the
    Gulliver suite.

    It is intended to be a drop-in replacement for the ROOT-based
    minimizers :js:data:`I3GulliverMinuitFactory` and
    :js:data:`I3GulliverMinuit2Factory` found in the :ref:`Gulliver`
    suite. `iminuit`_ is a stand alone Python package which contains
    Minuit2. It is relativly well maintained and unlike the
    version which comes with ROOT, it does not print anything to stdout
    when you set the print level to zero.

    If you do not have iminuit, it can be insalled very easily using
    the following command: ``pip install iminuit``

    Parameters
    ----------
    name : string, optional
        String for the Gulliver module to identify the minimizer
    tolerance: float, optional
        Tolerance for finding the minimum
    MaxIterations: int, optional
        Maximum number of iterations to perform before giving up
    MinuitPrintLevel: int, optional
        Set print level: 0 = quiet, 1 = normal, 2 = paranoid,
        3 = really paranoid
    MinuitStrategy: int,optional
        0 = fast, 1 = default, 2 = slow but valid
    Algorithm: string,optional
        Currently SIMPLEX, MIGRAD
    FlatnessCheck: noop, not implemented
    WithGradients: bool, optional
        Whether to use analytic gradients
    CheckGradients: noop, iminuit does not check the first gradient numerically
    IgnoreEDM: bool, optional
        Ignore EDM when checking for convergence. If True requires that fmin be both valid and accurate.

    See also
    --------
    Further reading: `Wikipedia`_, `iminuit documentation`_,
    `Minuit CERN page`_, :doi:`Minuit paper<10.1016/0010-4655(75)90039-9>`.

    .. _iminuit:
        https://github.com/scikit-hep/iminuit

    .. _Wikipedia:
        https://en.wikipedia.org/wiki/MINUIT

    .. _iminuit documentation:
        https://iminuit.readthedocs.io/en/stable/

    .. _Minuit CERN page:
        https://root.cern/topical/#minuit

    """
    def __init__(self, name="iminuit", Tolerance=0.1, MaxIterations=10000,
                 MinuitPrintLevel=0, MinuitStrategy=2, Algorithm='SIMPLEX',
                 FlatnessCheck=False, WithGradients=False, CheckGradient=False, IgnoreEDM=False):
        super(IMinuitMinimizer, self).__init__()

        if not iminuit:
            icetray.logging.log_fatal(
                "IMinuitMinimizer requires the python package iminuit, which "
                "does not appear to be installed. You can install it "
                "with pip.", unit="IMinuit")
        if IMINUIT_MAJOR_VERSION < 2:
            icetray.logging.log_warn(
                "It appears your iminuit version is outdated. Consider upgrading "
                "with pip.", unit="IMinuit")

        self.name = name
        self.tolerance = Tolerance
        self.max_iterations = MaxIterations
        self.print_level = MinuitPrintLevel
        self.strategy = MinuitStrategy
        self.algorithm = Algorithm.upper()
        self.ignore_edm = IgnoreEDM
        self.with_gradients = WithGradients
        self.check_gradients = CheckGradient
        self.flatness_check = FlatnessCheck

        self.CheckParameters()

    def CheckParameters(self):
        if self.algorithm not in ['SIMPLEX', 'MIGRAD']:
            icetray.logging.log_warn(
                f'{self.name} {self.algorithm} is not implemented in i3minuit. Reverting to SIMPLEX')
            self.algorithm = 'SIMPLEX'

        if self.with_gradients and self.algorithm == 'SIMPLEX':
            icetray.logging.log_warn(f'{self.name} The "SIMPLEX" algorithm does not work with gradients. Disabling!')
            self.with_gradients = False

        if not self.ignore_edm and self.algorithm == 'SIMPLEX':
            icetray.logging.log_warn(
                f'{self.name} According to Minuit2 manual of SIMPLEX the estimate of EDM should not be used. Ignoring!')
            self.ignore_edm = True

        if self.check_gradients:
            icetray.logging.log_warn(
                f'{self.name} It seems you want to do an initial check of the analytical gradient '
                'numerically in Minuit. However, iminuit defaults to CheckGradient=false so turning off this check.')
            self.check_gradients = False

        if self.flatness_check:
            icetray.logging.log_warn(
                f'{self.name} It seems you want to run I3MinimizerUtils::CheckMinimum but this is not implemented '
                'in python for use with iminuit yet. Setting FlatnessCheck=False')
            self.flatness_check = False

    def GetName(self):
        return self.name

    def UsesGradient(self):
        return self.with_gradients

    def Minimize(self, llh, parspecs):
        # Define a function that iminuit can understand which llh.
        def minfunc(*vals):
            # Call the log-liklihood function.
            return llh(vals, False)

        def minfunc_grad(*vals):
            # Call the log-liklihood function.
            return llh(vals, True)[1]

        # List of the names of parameters to the log-liklihood function
        param_names = []
        errors = {}
        limits = {}
        # Additional arguments to Minuit
        minuit_args = {}

        # Loop over the all of the parameters givin to us by gulliver and
        # translate that information into a format that iminuit can understand.
        for spec in parspecs:

            # Add the parameter name to the list of parameter names.
            param_names.append(spec.name)

            # Set the initial value of the parameter.
            minuit_args[spec.name] = spec.initval

            # Set the stepsize of the parameter.
            if IMINUIT_MAJOR_VERSION < 2:
                minuit_args["error_" + spec.name] = spec.stepsize
            else:
                errors[spec.name] = spec.stepsize

            # If this parameter has any boundries set those as well.
            if (spec.minval != spec.maxval and
                    isfinite(spec.minval) and
                    isfinite(spec.maxval)):
                if IMINUIT_MAJOR_VERSION < 2:
                    minuit_args["limit_" + spec.name] = (spec.minval, spec.maxval)
                else:
                    limits[spec.name] = (spec.minval, spec.maxval)

        icetray.logging.log_debug(
            "%s: begining minimization with parameters %r %r" % (
                self.name, param_names, minuit_args),
            unit="IMinuit")

        if IMINUIT_MAJOR_VERSION < 2:
            minuit_args["errordef"] = 0.5
            minuit_args["forced_parameters"] = param_names
        else:
            minuit_args["name"] = param_names

        # Setup the minimization with minuit.
        minimizer = iminuit.Minuit(minfunc,
                                   grad=minfunc_grad if self.with_gradients else None,
                                   **minuit_args)

        minimizer.print_level=self.print_level
        if IMINUIT_MAJOR_VERSION < 2:
            minimizer.tol = self.tolerance
            minimizer.set_strategy(self.strategy)
        else:
            for err in errors:
                minimizer.errors[err] = errors[err]
            for lim in limits:
                minimizer.limits[lim] = limits[lim]

            # constant
            minimizer.errordef=iminuit.Minuit.LIKELIHOOD
            minimizer.strategy = self.strategy
            # match tolerance with what's used in I3GulliverMinuit2
            # note that this is will make edm=self.tolerance*errordef (or edm=0.5*self.tolerance for LIKELIHOOD)
            minimizer.tol=self.tolerance/0.002 if self.algorithm == 'MIGRAD' else self.tolerance
            minimizer.precision=finfo("float32").eps

        # Perform the actual minimization.
        if self.algorithm == 'SIMPLEX':
            minimizer.simplex(ncall=self.max_iterations)
        elif self.algorithm == 'MIGRAD':
            minimizer.migrad(ncall=self.max_iterations)

        if IMINUIT_MAJOR_VERSION < 2:
            icetray.logging.log_debug(
                "%s: migrad finished after %d calls with OK=%d with params=%r "
                "and fval=%r" % (
                    self.name, minimizer.ncalls, minimizer.migrad_ok(),
                    minimizer.values, minimizer.fval),
                unit="IMinuit")
        else:
            icetray.logging.log_debug(
                "%s: migrad finished after %d calls and %d gradient calls with OK=%d with params=%r "
                "and fval=%r" % (
                    self.name, minimizer.nfcn, minimizer.ngrad, minimizer.valid,
                    minimizer.values, minimizer.fval),
                unit="IMinuit")

        # Create a data object that gulliver can understand.
        result = gulliver.I3MinimizerResult(len(param_names))

        # Tell it if the minimizer converged on a real minimum.
        if IMINUIT_MAJOR_VERSION < 2:
            success = True if self.ignore_edm else minimizer.migrad_ok()
        else:
            success = isfinite(minimizer.fval) and (
                not minimizer.fmin.has_reached_call_limit if self.ignore_edm else (minimizer.valid and minimizer.accurate))

        # Tell it the value of the log-lilkihood at the minimum.
        result.minval = minimizer.fval

        # Tell it the value of each of the parameaters of the minimum.
        for i, x in enumerate(param_names):
            result.par[i] = minimizer.values[x]

        result.converged = success
        return result

