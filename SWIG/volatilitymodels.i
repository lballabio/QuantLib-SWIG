
/*
 Copyright (C) 2000, 2001, 2002 RiskMap srl

 This file is part of QuantLib, a free-software/open-source library
 for financial quantitative analysts and developers - http://quantlib.org/

 QuantLib is free software: you can redistribute it and/or modify it
 under the terms of the QuantLib license.  You should have received a
 copy of the license along with this program; if not, please email
 <quantlib-dev@lists.sf.net>. The license is also available online at
 <https://www.quantlib.org/license.shtml>.

 This program is distributed in the hope that it will be useful, but WITHOUT
 ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 FOR A PARTICULAR PURPOSE.  See the license for more details.
*/

#ifndef quantlib_volatilitymodels_i
#define quantlib_volatilitymodels_i

%include common.i
%include types.i
%include date.i
%include timeseries.i
%include optimizers.i

%{
using QuantLib::ConstantEstimator;
using QuantLib::SimpleLocalEstimator;
using QuantLib::GarmanKlassSigma1;
using QuantLib::ParkinsonSigma;
using QuantLib::GarmanKlassSigma3;
using QuantLib::GarmanKlassSigma4;
using QuantLib::GarmanKlassSigma5;
using QuantLib::GarmanKlassSigma6;
using QuantLib::Garch11;
%}

class ConstantEstimator {
  public:
    ConstantEstimator(Size size);
    TimeSeries<Volatility> calculate(const TimeSeries<Volatility>&);
};


class ParkinsonSigma {
  public:
    ParkinsonSigma(Real yearFraction);
    TimeSeries<Volatility> calculate(const TimeSeries<IntervalPrice>&);
};


class GarmanKlassSigma1 {
  public:
    GarmanKlassSigma1(Real yearFraction, Real marketOpenFraction);
    TimeSeries<Volatility> calculate(const TimeSeries<IntervalPrice>&);
};

class GarmanKlassSigma3 {
  public:
    GarmanKlassSigma3(Real yearFraction, Real marketOpenFraction);
    TimeSeries<Volatility> calculate(const TimeSeries<IntervalPrice>&);
};

class GarmanKlassSigma4 {
  public:
    GarmanKlassSigma4(Real yearFraction);
    TimeSeries<Volatility> calculate(const TimeSeries<IntervalPrice>&);
};

class GarmanKlassSigma5 {
  public:
    GarmanKlassSigma5(Real yearFraction);
    TimeSeries<Volatility> calculate(const TimeSeries<IntervalPrice>&);
};

class GarmanKlassSigma6 {
  public:
    GarmanKlassSigma6(Real yearFraction, Real marketOpenFraction);
    TimeSeries<Volatility> calculate(const TimeSeries<IntervalPrice>&);
};


class Garch11 {
  public:
    enum Mode { MomentMatchingGuess, GammaGuess, BestOfTwo, DoubleOptimization };
    Garch11(Real a, Real b, Real vl);
    Garch11(const TimeSeries<Volatility>& qs,
            Garch11::Mode mode = Garch11::BestOfTwo);
    Real alpha() const;
    Real beta() const;
    Real omega() const;
    Real ltVol() const;
    Real logLikelihood() const;
    Garch11::Mode mode() const;
    TimeSeries<Volatility> calculate(const TimeSeries<Volatility>& quoteSeries);
    void calibrate(const TimeSeries<Volatility>& quoteSeries);
    void calibrate(const TimeSeries<Volatility>& quoteSeries,
                   OptimizationMethod& method,
                   const EndCriteria& endCriteria);
    void calibrate(const TimeSeries<Volatility>& quoteSeries,
                   OptimizationMethod& method,
                   const EndCriteria& endCriteria,
                   const Array& initialGuess);
    Real forecast(Real r, Real sigma2) const;
};


#endif
