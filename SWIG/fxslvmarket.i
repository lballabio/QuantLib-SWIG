/*
 Copyright (C) 2026 Raghav Subbarao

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

/* FX pair market and vol surface of the custom QuantLib build
   (ql/experimental/fxslv/): pair conventions, expiry cut and tenor dates,
   vol events, the trading-time clock, the variance surfaces and FxPairMarket.
*/

#ifndef quantlib_fxslv_market_i
#define quantlib_fxslv_market_i

%include fxslv.i
%include stochasticprocess.i
%include null.i

%{
#include <ql/experimental/fxslv/conventions/fxexpirycut.hpp>
#include <ql/experimental/fxslv/conventions/fxpairconventions.hpp>
#include <ql/experimental/fxslv/conventions/fxtenorexpiry.hpp>
#include <ql/experimental/fxslv/tradingtime/tradingtimetermstructure.hpp>
#include <ql/experimental/fxslv/tradingtime/tradingtimedaycounter.hpp>
#include <ql/experimental/fxslv/tradingtime/tradingtimeyieldtermstructure.hpp>
#include <ql/experimental/fxslv/fxeventvariance.hpp>
#include <ql/experimental/fxslv/fxvariancesurface.hpp>
#include <ql/experimental/fxslv/fxvolsurfacebuilder.hpp>
#include <ql/experimental/fxslv/fxpairmarket.hpp>
#include <ql/experimental/fxslv/fxfdvanillaengine.hpp>
#include <ql/experimental/fxslv/fxvolquotesensitivities.hpp>
#include <ql/experimental/fxslv/fxsurfacedynamics.hpp>
#include <ql/experimental/fxslv/fxmarketchange.hpp>
#include <ql/experimental/fxslv/fxpositionpricer.hpp>
#include <ql/experimental/fxslv/fxriskengine.hpp>
#include <ql/experimental/fxslv/fxvanillagreeks.hpp>
#include <ql/experimental/fxslv/fxpnlexplain.hpp>

using QuantLib::FxExpiryCut;
using QuantLib::FxPairConventions;
using QuantLib::fxDeliveryDate;
using QuantLib::fxExpiryDate;
using QuantLib::fxExpiryDates;
using QuantLib::TradingTimeEvent;
using QuantLib::JumpTradingTimeEvent;
using QuantLib::DiffuseTradingTimeEvent;
using QuantLib::TradingTimeTermStructure;
using QuantLib::TradingTimeDayCounter;
using QuantLib::onSameTimeAxis;
using QuantLib::FxFdBlackScholesVanillaEngine;
using QuantLib::TradingTimeYieldTermStructure;
using QuantLib::FxVolEvent;
using QuantLib::fxPendingEvents;
using QuantLib::fxEventPrecedesExpiry;
using QuantLib::fxEventVariance;
using QuantLib::makeFxEventTradingTime;
using QuantLib::FxVarianceSurface;
using QuantLib::FxVolInterpolation;
using QuantLib::FxVolSurfaceConfig;
using QuantLib::FxVolQuotes;
using QuantLib::checkFxVolQuotes;
using QuantLib::makeFxVolSurface;
using QuantLib::FxExpiryQuotes;
using QuantLib::FxPairMarket;
using QuantLib::FxLocalSmileSensitivities;
using QuantLib::FxSmileSensitivityMethod;
using QuantLib::FxVolQuoteShift;
using QuantLib::fxZeroVolQuoteShift;
using QuantLib::FxTenorWeighting;
using QuantLib::FxVolQuoteWeightings;
using QuantLib::fxAtmShift;
using QuantLib::fxRiskReversalShift;
using QuantLib::fxButterflyShift;
using QuantLib::fxBucketedShifts;
using QuantLib::FxVolQuoteSensitivities;
using QuantLib::FxSurfaceDynamics;
using QuantLib::FxStickyStrikeDynamics;
using QuantLib::FxStickyDeltaDynamics;
using QuantLib::FxSkewStickinessDynamics;
using QuantLib::FxModelImpliedDynamics;
using QuantLib::fxSkewStickinessRatio;
using QuantLib::FxMarketChange;
using QuantLib::FxSpotChange;
using QuantLib::FxVolQuoteChange;
using QuantLib::FxRateChange;
using QuantLib::FxRollChange;
using QuantLib::FxDecayChange;
using QuantLib::FxRollDownChange;
using QuantLib::fxStandardChanges;
using QuantLib::fxBucketedChanges;
using QuantLib::FxBlackInputs;
using QuantLib::fxBlackInputs;
using QuantLib::FxPositionPricer;
using QuantLib::FxBlackVanillaPricer;
using QuantLib::FxLocalVolVanillaPricer;
using QuantLib::FxFrozenLocalVolVanillaPricer;
using QuantLib::FxSensitivities;
using QuantLib::FxRiskEngine;
using QuantLib::FxPremiumAdjustedGreeks;
using QuantLib::FxVanillaGreeks;
using QuantLib::fxVanillaGreeks;
using QuantLib::fxVanillaCrossTerms;
using QuantLib::FxPnlExplain;
using QuantLib::fxPnlExplain;
using QuantLib::fxSpotCrossTerms;
using QuantLib::fxPnlExplainByKind;
%}


// ---------------------------------------------------------------------------
// Conventions
// ---------------------------------------------------------------------------

// Struct members are read as copies.  By default SWIG reads a member of
// class type as a pointer into its struct, which dangles once the struct
// is freed; a temporary, such as the copy market.quotes() returns, is
// freed as soon as its member is read, so market.quotes().atms read freed
// memory.  With natural variables, vector and string members convert to
// tuples and strings; members of the class types below are copied.  Both
// are switched off at the end of this file.
%naturalvar;
%define FX_COPY_ON_READ(T)
%typemap(out) const T& %{
    $result = SWIG_NewPointerObj(new T(*$1), $descriptor(T*), SWIG_POINTER_OWN);
%}
%enddef
FX_COPY_ON_READ(Date)
FX_COPY_ON_READ(FxVolQuotes)
FX_COPY_ON_READ(FxPremiumAdjustedGreeks)
FX_COPY_ON_READ(FxTenorWeighting)
FX_COPY_ON_READ(Array)
FX_COPY_ON_READ(Matrix)

class FxExpiryCut {
  public:
    explicit FxExpiryCut(Natural hour, Natural minute = 0);
    Real timeOfDay() const;
    bool precedes(const Date& date, Real timeOfDay, const Date& expiry) const;
};

class FxPairConventions {
  public:
    FxPairConventions(std::string foreignCurrency,
                      std::string domesticCurrency,
                      FxSettleConvention settlement,
                      FxExpiryCut cut,
                      DeltaVolQuote::DeltaType deltaType,
                      DeltaVolQuote::AtmType atmType,
                      FxRrBfQuotes::FlyType flyType);
    FxPairConventions(std::string foreignCurrency,
                      std::string domesticCurrency,
                      FxSettleConvention settlement,
                      FxExpiryCut cut,
                      DeltaVolQuote::DeltaType deltaType,
                      DeltaVolQuote::AtmType atmType,
                      FxRrBfQuotes::FlyType flyType,
                      DeltaVolQuote::DeltaType longDatedDeltaType,
                      const Period& longDatedAfter = 1 * Years);
    std::string foreignCurrency() const;
    std::string domesticCurrency() const;
    std::string name() const;
    FxSettleConvention settlement() const;
    FxExpiryCut cut() const;
    DeltaVolQuote::DeltaType deltaType() const;
    DeltaVolQuote::DeltaType longDatedDeltaType() const;
    Period longDatedAfter() const;
    DeltaVolQuote::DeltaType deltaType(const Date& tradeDate, const Date& expiry) const;
    DeltaVolQuote::AtmType atmType() const;
    FxRrBfQuotes::FlyType flyType() const;
    FxPairConventions withFlyType(FxRrBfQuotes::FlyType flyType) const;
};

Date fxDeliveryDate(const Date& tradeDate, const Period& tenor, const FxSettleConvention& settlement);
Date fxExpiryDate(const Date& tradeDate, const Period& tenor, const FxSettleConvention& settlement);
std::vector<Date> fxExpiryDates(const Date& tradeDate,
                                const std::vector<Period>& tenors,
                                const FxSettleConvention& settlement);


// ---------------------------------------------------------------------------
// Trading time
// ---------------------------------------------------------------------------

%shared_ptr(TradingTimeEvent)
class TradingTimeEvent {
  private:
    TradingTimeEvent();
  public:
    Real start() const;
    Real end() const;
    Handle<Quote> weight() const;
    Real released(Real day) const;
    Real releaseRate(Real day) const;
    bool allowsNegativeWeight() const;
};

%shared_ptr(JumpTradingTimeEvent)
class JumpTradingTimeEvent : public TradingTimeEvent {
  public:
    JumpTradingTimeEvent(const Date& date, Real timeOfDay, Handle<Quote> weight);
};

%shared_ptr(DiffuseTradingTimeEvent)
class DiffuseTradingTimeEvent : public TradingTimeEvent {
  public:
    DiffuseTradingTimeEvent(const Date& startDate,
                            Real startTimeOfDay,
                            const Date& endDate,
                            Real endTimeOfDay,
                            Handle<Quote> weight);
};

#if defined(SWIGCSHARP)
SWIG_STD_VECTOR_ENHANCED( ext::shared_ptr<TradingTimeEvent> )
#endif
%template(TradingTimeEventVector) std::vector<ext::shared_ptr<TradingTimeEvent> >;

%shared_ptr(TradingTimeTermStructure)
class TradingTimeTermStructure : public TermStructure {
  public:
    TradingTimeTermStructure(const Date& referenceDate,
                             Calendar calendar = WeekendsOnly(),
                             Real holidayWeight = 0.2,
                             std::vector<ext::shared_ptr<TradingTimeEvent> > events = std::vector<ext::shared_ptr<TradingTimeEvent> >());
    Time tradingTime(const Date& d1, const Date& d2) const;
    Time tradingTime(const Date& d) const;
    Time tradingTime(Time t) const;
    Time calendarTime(Time tradingTime) const;
    Real holidayWeight() const;
    std::vector<ext::shared_ptr<TradingTimeEvent> > events() const;
    std::vector<std::pair<Time, Time> > eventIntervals() const;
};

%template(TradingTimeTermStructureHandle) Handle<TradingTimeTermStructure>;
%template(RelinkableTradingTimeTermStructureHandle) RelinkableHandle<TradingTimeTermStructure>;

class TradingTimeDayCounter : public DayCounter {
  public:
    explicit TradingTimeDayCounter(const Handle<TradingTimeTermStructure>& tradingTime);
    static ext::shared_ptr<TradingTimeTermStructure> tradingTimeOf(const DayCounter& dc);
};

bool onSameTimeAxis(const DayCounter& d1, const DayCounter& d2);

%shared_ptr(TradingTimeYieldTermStructure)
class TradingTimeYieldTermStructure : public YieldTermStructure {
  public:
    TradingTimeYieldTermStructure(Handle<YieldTermStructure> curve,
                                  Handle<TradingTimeTermStructure> tradingTime);
    Handle<YieldTermStructure> calendarTimeCurve() const;
    Handle<TradingTimeTermStructure> tradingTime() const;
};


// ---------------------------------------------------------------------------
// Vol events
// ---------------------------------------------------------------------------

struct FxVolEvent {
    Date date;
    Real timeOfDay;
    Real variance;
    %extend {
        //! An event releasing ATM total variance at a time of day (New York clock) on a date.
        FxVolEvent(const Date& date, Real timeOfDay, Real variance) {
            return new FxVolEvent{date, timeOfDay, variance};
        }
    }
};

%template(FxVolEventVector) std::vector<FxVolEvent>;

std::vector<FxVolEvent> fxPendingEvents(const std::vector<FxVolEvent>& events,
                                        const Date& valuationDate,
                                        Real valuationTime = 1.0);
bool fxEventPrecedesExpiry(const FxVolEvent& event, const Date& expiry, const FxExpiryCut& cut);
Real fxEventVariance(const std::vector<FxVolEvent>& events,
                     const Date& valuationDate,
                     const Date& expiry,
                     const FxExpiryCut& cut,
                     Real valuationTime = 1.0);
ext::shared_ptr<TradingTimeTermStructure>
makeFxEventTradingTime(const Date& referenceDate,
                       const std::vector<Date>& pillars,
                       const std::vector<Volatility>& atmVols,
                       const std::vector<FxVolEvent>& events,
                       const FxExpiryCut& cut,
                       const Calendar& calendar,
                       Real holidayWeight,
                       Real valuationTime = 1.0);


// ---------------------------------------------------------------------------
// Variance surfaces
// ---------------------------------------------------------------------------

#if defined(SWIGCSHARP)
SWIG_STD_VECTOR_ENHANCED( ext::shared_ptr<FxSmileSection> )
#endif
%template(FxSmileSectionVector) std::vector<ext::shared_ptr<FxSmileSection> >;

enum class FxVolInterpolation { Ncp, Clark };

#if defined(SWIGPYTHON)
%pythoncode %{
class FxVolInterpolation:
    """How a surface interpolates smiles between pillars (C++ enum class FxVolInterpolation)."""
    Ncp = FxVolInterpolation_Ncp
    Clark = FxVolInterpolation_Clark
%}
#endif


/* In C++ the surfaces derive from BlackVarianceTermStructure, which the
   wrappers don't declare; BlackVolTermStructure is the declared base, so a
   surface can be put in a BlackVolTermStructureHandle. */
%shared_ptr(FxVarianceSurface)
class FxVarianceSurface : public BlackVolTermStructure {
  public:
    FxVarianceSurface(FxSmileModel model,
                      FxVolInterpolation interpolation,
                      const Date& referenceDate,
                      const Handle<Quote>& spot,
                      const std::vector<Date>& pillars,
                      const std::vector<Handle<Quote> >& atms,
                      const std::vector<std::vector<Handle<Quote> > >& rrs,
                      const std::vector<std::vector<Handle<Quote> > >& bfs,
                      const std::vector<Real>& deltas,
                      const Handle<YieldTermStructure>& forTs,
                      const Handle<YieldTermStructure>& domTs,
                      const Handle<TradingTimeTermStructure>& timesTs,
                      const FxPairConventions& conventions,
                      const Calendar& cal = WeekendsOnly(),
                      BusinessDayConvention bdc = Following,
                      bool forceMonotoneVariance = true,
                      Time nodeSpacing = 1.0 / 365);
    Real atmVar(Date d) const;
    Real atmVol(Date d) const;
    Real fwd(const Date& expiry) const;
    Real fwd(Time t) const;
    FxSmileModel smileModel() const;
    FxVolInterpolation interpolation() const;
    FxPairConventions conventions() const;
    Handle<Quote> spot() const;
    std::vector<ext::shared_ptr<FxSmileSection> > pillarSmileSections() const;
    std::vector<Date> pillarDates() const;
    ext::shared_ptr<FxSmileSection> pillarSmileSection(Size pillar) const;
    FxSettleConvention settlement() const;
    FxExpiryCut expiryCut() const;
    Volatility marketVol(const Date& expiry, Real strike) const;
    Time expiryTime(const Date& expiry, const FxExpiryCut& cut) const;
    Real varianceToCut(const Date& expiry, Real strike, const FxExpiryCut& cut) const;
    Volatility marketVol(const Date& expiry, Real strike, const FxExpiryCut& cut) const;
    Handle<TradingTimeTermStructure> tradingTimeStructure() const;
    Handle<YieldTermStructure> domesticDiscountCurve() const;
    Handle<YieldTermStructure> foreignDiscountCurve() const;
};

// ---------------------------------------------------------------------------
// Quotes, configuration and the surface builder
// ---------------------------------------------------------------------------

struct FxVolSurfaceConfig {
    explicit FxVolSurfaceConfig(FxSmileModel model = FxSmileModel::Sabr,
                                FxVolInterpolation interpolation = FxVolInterpolation::Ncp,
                                Real holidayWeight = 0.2);
    FxSmileModel model;
    FxVolInterpolation interpolation;
    Real holidayWeight;
};

struct FxVolQuotes {
    FxVolQuotes();
    FxVolQuotes(std::vector<Period> tenors,
                std::vector<Real> deltas,
                std::vector<Volatility> atms,
                std::vector<std::vector<Volatility> > riskReversals,
                std::vector<std::vector<Volatility> > butterflies);
    std::vector<Period> tenors;
    std::vector<Real> deltas;
    std::vector<Volatility> atms;
    std::vector<std::vector<Volatility> > riskReversals;
    std::vector<std::vector<Volatility> > butterflies;
};

void checkFxVolQuotes(const FxVolQuotes& quotes, const std::string& pair);

ext::shared_ptr<FxVarianceSurface>
makeFxVolSurface(const Date& asOf,
                 const FxPairConventions& conventions,
                 const Handle<Quote>& spot,
                 const FxVolQuotes& quotes,
                 const Handle<YieldTermStructure>& foreignCurve,
                 const Handle<YieldTermStructure>& domesticCurve,
                 const std::vector<FxVolEvent>& events,
                 const FxVolSurfaceConfig& config,
                 Real valuationTime = 1.0);


// ---------------------------------------------------------------------------
// The market of a pair
// ---------------------------------------------------------------------------

struct FxExpiryQuotes {
    Volatility atm;
    std::vector<Volatility> riskReversals;
    std::vector<Volatility> smileFlies;
    %extend {
        FxExpiryQuotes(Volatility atm,
                       const std::vector<Volatility>& riskReversals,
                       const std::vector<Volatility>& smileFlies) {
            return new FxExpiryQuotes{atm, riskReversals, smileFlies};
        }
    }
};

/* How the vol at a strike moves with the ATM, risk reversals and
   butterflies (smile strangles) of its expiry, vol per vol. */
struct FxLocalSmileSensitivities {
    Real strike;
    Volatility vol;
    Real atm;
    std::vector<Real> riskReversals;
    std::vector<Real> butterflies;
};

#if defined(SWIGCSHARP)
SWIG_STD_VECTOR_ENHANCED( FxLocalSmileSensitivities )
#endif
%template(FxLocalSmileSensitivitiesVector) std::vector<FxLocalSmileSensitivities>;

enum class FxSmileSensitivityMethod { Refit, ImplicitFunction };

#if defined(SWIGPYTHON)
%pythoncode %{
class FxSmileSensitivityMethod:
    """How localSmileSensitivities finds a fitted smile's response to a quote
    (C++ enum class FxSmileSensitivityMethod)."""
    Refit = FxSmileSensitivityMethod_Refit
    ImplicitFunction = FxSmileSensitivityMethod_ImplicitFunction
%}
#endif

class FxPairMarket {
  public:
    FxPairMarket(const Date& asOf,
                 FxPairConventions conventions,
                 Real spot,
                 Handle<YieldTermStructure> foreignCurve,
                 Handle<YieldTermStructure> domesticCurve,
                 FxVolQuotes quotes,
                 std::vector<FxVolEvent> events = std::vector<FxVolEvent>(),
                 FxVolSurfaceConfig config = FxVolSurfaceConfig());

    // market data
    bool isCopyOf(const FxPairMarket& other) const;
    Date asOf() const;
    FxPairConventions conventions() const;
    Real spot() const;
    Handle<Quote> spotQuote() const;
    Handle<YieldTermStructure> foreignCurve() const;
    Handle<YieldTermStructure> domesticCurve() const;
    FxVolQuotes quotes() const;
    std::vector<FxVolEvent> events() const;
    Real valuationTime() const;
    FxVolSurfaceConfig config() const;
    std::vector<Date> pillars() const;

    // forwards
    std::pair<DiscountFactor, DiscountFactor> settlementDiscounts(const Date& expiry) const;
    Real forward(const Date& expiry) const;

    // vols
    const ext::shared_ptr<FxVarianceSurface>& volSurface() const;
    Volatility marketVol(const Date& expiry, Real strike) const;
    Volatility marketVol(const Date& expiry, Real strike, const FxExpiryCut& cut) const;
    ext::shared_ptr<FxSmileSection> smileSection(const Date& expiry, const FxExpiryQuotes& quotes) const;
    FxExpiryQuotes expiryQuotes(const Date& expiry) const;
    std::vector<FxLocalSmileSensitivities>
    localSmileSensitivities(const Date& expiry,
                            const std::vector<Real>& strikes,
                            Volatility bump = 1.0e-3,
                            FxSmileSensitivityMethod method =
                                FxSmileSensitivityMethod::ImplicitFunction) const;
    FxLocalSmileSensitivities
    localSmileSensitivities(const Date& expiry,
                            Real strike,
                            Volatility bump = 1.0e-3,
                            FxSmileSensitivityMethod method =
                                FxSmileSensitivityMethod::ImplicitFunction) const;

    // the market on the trading-time clock
    Handle<TradingTimeTermStructure> tradingTime() const;
    DayCounter tradingTimeDayCounter() const;
    Handle<YieldTermStructure> tradingTimeDomesticCurve() const;
    Handle<YieldTermStructure> tradingTimeForeignCurve() const;
    ext::shared_ptr<GeneralizedBlackScholesProcess> blackProcess() const;
    ext::shared_ptr<GeneralizedBlackScholesProcess>
    localVolProcess(doubleOrNull fallback = Null<Real>()) const;

    // other markets
    FxPairMarket withSpot(Real spot) const;
    FxPairMarket withCurves(Handle<YieldTermStructure> foreignCurve,
                            Handle<YieldTermStructure> domesticCurve) const;
    FxPairMarket withQuotes(FxVolQuotes quotes) const;
    FxPairMarket withEvents(std::vector<FxVolEvent> events) const;
    FxPairMarket withValuationTime(Real valuationTime) const;
    FxPairMarket smileStrangles() const;
    FxPairMarket rolled(const Date& next) const;
    FxPairMarket decayed(const Date& next) const;
};


// ---------------------------------------------------------------------------
// How the surface moves with its quotes
// ---------------------------------------------------------------------------

/* A direction in which to move a pair's vol quotes: q + size * direction,
   the direction in the shape of the market's quotes. */
struct FxVolQuoteShift {
    std::string name;
    FxVolQuotes direction;
    FxVolQuotes applied(const FxVolQuotes& quotes, Real size) const;
    %extend {
        FxVolQuoteShift(const std::string& name, const FxVolQuotes& direction) {
            return new FxVolQuoteShift{name, direction};
        }
    }
};

#if defined(SWIGCSHARP)
SWIG_STD_VECTOR_ENHANCED( FxVolQuoteShift )
#endif
%template(FxVolQuoteShiftVector) std::vector<FxVolQuoteShift>;

FxVolQuoteShift fxZeroVolQuoteShift(const FxPairMarket& market, std::string name = "");

/* How far each tenor moves per move of the reference tenor, (Tref/T)^exponent:
   by default per move of the 1M, by the square root of time. */
class FxTenorWeighting {
  public:
    explicit FxTenorWeighting(const Period& reference = Period(1, Months), Real exponent = 0.5);
    static FxTenorWeighting parallel();
    Period reference() const;
    Real exponent() const;
    Real weight(Time t) const;
    std::string name() const;
};

struct FxVolQuoteWeightings {
    FxTenorWeighting atm;
    FxTenorWeighting riskReversals;
    FxTenorWeighting butterflies;
    %extend {
        FxVolQuoteWeightings(const FxTenorWeighting& atm = FxTenorWeighting(),
                             const FxTenorWeighting& riskReversals = FxTenorWeighting(),
                             const FxTenorWeighting& butterflies = FxTenorWeighting()) {
            return new FxVolQuoteWeightings{atm, riskReversals, butterflies};
        }
    }
};

// named with their weighting: "ATM (1M)", "risk reversals (1M)", "butterflies (1M)"
FxVolQuoteShift fxAtmShift(const FxPairMarket& market,
                           const FxTenorWeighting& weighting = FxTenorWeighting());
FxVolQuoteShift fxRiskReversalShift(const FxPairMarket& market,
                                    const FxTenorWeighting& weighting = FxTenorWeighting());
FxVolQuoteShift fxButterflyShift(const FxPairMarket& market,
                                 const FxTenorWeighting& weighting = FxTenorWeighting());
// one per quote: each tenor's ATM, then its RRs and BFs by delta ("3M 25RR")
std::vector<FxVolQuoteShift> fxBucketedShifts(const FxPairMarket& market);

/* The market moved by each shift is built once and kept; the total vol's
   response is then read at any expiry and strike, for a whole book.
   vanillaVegas: a European vanilla's vega to each shift, per 0.01 of it. */
class FxVolQuoteSensitivities {
  public:
    FxVolQuoteSensitivities(FxPairMarket market,
                            std::vector<FxVolQuoteShift> shifts,
                            std::vector<Real> steps = std::vector<Real>(1, 1.0e-3));
    FxPairMarket market() const;
    Size size() const;
    FxVolQuoteShift shift(Size i) const;
    Real step(Size i) const;
    FxPairMarket shifted(Size i, bool up) const;
    static Real totalVol(const FxPairMarket& market, const Date& expiry, Real strike);
    Real totalVolSensitivity(Size i, const Date& expiry, Real strike) const;
    Real totalVolConvexity(Size i, const Date& expiry, Real strike) const;
    std::vector<Real> totalVolSensitivities(const Date& expiry, Real strike) const;
    std::vector<Real> vanillaVegas(const VanillaOption& option, Real notional = 1.0) const;
};


// ---------------------------------------------------------------------------
// Surface dynamics and Bartlett greeks
// ---------------------------------------------------------------------------

/* How the vol surface moves with the forward: on each smile,
   d rho(K) = alpha(K) df + kappa(K) df^2 + eps_b; on the market, marketAfter(). */
%shared_ptr(FxSurfaceDynamics)
class FxSurfaceDynamics {
  private:
    FxSurfaceDynamics();
  public:
    std::string name() const;
    Real volForwardSensitivity(const FxSmileSection& section, Rate strike) const;
    Real volForwardConvexity(const FxSmileSection& section, Rate strike) const;
    FxPairMarket marketAfter(const FxPairMarket& market, Real spot) const;
};

%shared_ptr(FxStickyStrikeDynamics)
class FxStickyStrikeDynamics : public FxSurfaceDynamics {
  public:
    FxStickyStrikeDynamics();
};

%shared_ptr(FxStickyDeltaDynamics)
class FxStickyDeltaDynamics : public FxSurfaceDynamics {
  public:
    explicit FxStickyDeltaDynamics(bool convexity = false);
    bool convexity() const;
};

%shared_ptr(FxSkewStickinessDynamics)
class FxSkewStickinessDynamics : public FxSurfaceDynamics {
  public:
    explicit FxSkewStickinessDynamics(Real ratio);
    Real ratio() const;
};

%shared_ptr(FxModelImpliedDynamics)
class FxModelImpliedDynamics : public FxSurfaceDynamics {
  public:
    explicit FxModelImpliedDynamics(doubleOrNull gammaCost = Null<Real>());
    doubleOrNull gammaCost() const;
};

%inline %{
    //! Black greeks with the dynamics' forward-correlated vol move in delta and gamma.
    FxForwardGreeks fxBartlettGreeks(const ext::shared_ptr<FxSmileSection>& section,
                                     const ext::shared_ptr<PlainVanillaPayoff>& payoff,
                                     const ext::shared_ptr<FxSurfaceDynamics>& dynamics,
                                     bool forwardPremium = true,
                                     Real notional = 1.0,
                                     bool notionalInForeignCurrency = true) {
        QL_REQUIRE(section, "no smile section given");
        QL_REQUIRE(payoff, "no payoff given");
        QL_REQUIRE(dynamics, "no surface dynamics given");
        return QuantLib::fxBartlettGreeks(*section, *payoff, *dynamics, forwardPremium, notional,
                                          notionalInForeignCurrency);
    }
%}

Real fxSkewStickinessRatio(const FxSmileSection& section, const FxSurfaceDynamics& dynamics);

// ---------------------------------------------------------------------------
// Market changes: what greeks and P&L explains are along
// ---------------------------------------------------------------------------

%shared_ptr(FxMarketChange)
class FxMarketChange {
  private:
    FxMarketChange();
  public:
    std::string name() const;
    FxPairMarket applied(const FxPairMarket& market, Real size) const;
    Real measured(const FxPairMarket& from, const FxPairMarket& to) const;
    Real step() const;
    bool isDifferentiable() const;
};

%template(FxMarketChangeVector) std::vector<ext::shared_ptr<FxMarketChange> >;

%shared_ptr(FxSpotChange)
class FxSpotChange : public FxMarketChange {
  public:
    explicit FxSpotChange(ext::shared_ptr<FxSurfaceDynamics> dynamics, Real step = 1.0e-3);
    const ext::shared_ptr<FxSurfaceDynamics>& dynamics() const;
};

%shared_ptr(FxVolQuoteChange)
class FxVolQuoteChange : public FxMarketChange {
  public:
    explicit FxVolQuoteChange(FxVolQuoteShift shift, Real step = 1.0e-3);
    FxVolQuoteShift shift() const;
};

%shared_ptr(FxRateChange)
class FxRateChange : public FxMarketChange {
  public:
    enum Curve { Domestic, Foreign };
    explicit FxRateChange(FxRateChange::Curve curve, Real step = 1.0e-4);
    FxRateChange::Curve curve() const;
};

%shared_ptr(FxRollChange)
class FxRollChange : public FxMarketChange {
  public:
    FxRollChange();
};

%shared_ptr(FxDecayChange)
class FxDecayChange : public FxMarketChange {
  public:
    FxDecayChange();
};

%shared_ptr(FxRollDownChange)
class FxRollDownChange : public FxMarketChange {
  public:
    explicit FxRollDownChange(FxPairMarket base);
    FxPairMarket base() const;
};

std::vector<ext::shared_ptr<FxMarketChange> >
fxStandardChanges(const FxPairMarket& market,
                  const ext::shared_ptr<FxSurfaceDynamics>& dynamics,
                  const FxVolQuoteWeightings& weightings = FxVolQuoteWeightings(),
                  Real spotStep = 1.0e-3,
                  Real volStep = 1.0e-3,
                  Real rateStep = 1.0e-4);

std::vector<ext::shared_ptr<FxMarketChange> >
fxBucketedChanges(const FxPairMarket& market,
                  const ext::shared_ptr<FxSurfaceDynamics>& dynamics,
                  Real spotStep = 1.0e-3,
                  Real volStep = 1.0e-3,
                  Real rateStep = 1.0e-4);

// ---------------------------------------------------------------------------
// Local-vol pricing
// ---------------------------------------------------------------------------

// finite differences with Dirichlet boundaries, which keep put-call parity
// (FdBlackScholesVanillaEngine misses it by the error of its boundary rows)
%shared_ptr(FxFdBlackScholesVanillaEngine)
class FxFdBlackScholesVanillaEngine : public PricingEngine {
  public:
    FxFdBlackScholesVanillaEngine(const ext::shared_ptr<GeneralizedBlackScholesProcess>& process,
                                  Size tGrid = 100,
                                  Size xGrid = 100,
                                  bool localVol = true);
};


// ---------------------------------------------------------------------------
// Risk: greeks as derivatives of a position's value along market changes
// ---------------------------------------------------------------------------

namespace std {
    %template(FxCrossTerm) pair<Size, Size>;
    %template(FxCrossTermVector) vector<pair<Size, Size> >;
}

struct FxBlackInputs {
    Real forward;
    Real totalVol;
    Real discount;
};

FxBlackInputs fxBlackInputs(const FxPairMarket& market, const Date& expiry, Real strike);

%shared_ptr(FxPositionPricer)
class FxPositionPricer {
  private:
    FxPositionPricer();
  public:
    Real value(const FxPairMarket& market) const;
};

%shared_ptr(FxBlackVanillaPricer)
class FxBlackVanillaPricer : public FxPositionPricer {
  public:
    FxBlackVanillaPricer(Option::Type type, Real strike, Date expiry, Real notional = 1.0e6);
    FxBlackVanillaPricer(const VanillaOption& option, Real notional = 1.0e6);
};

%shared_ptr(FxLocalVolVanillaPricer)
class FxLocalVolVanillaPricer : public FxPositionPricer {
  public:
    FxLocalVolVanillaPricer(const VanillaOption& option,
                            FxPairMarket market,
                            Real notional = 1.0e6,
                            Size tGrid = 100,
                            Size xGrid = 100,
                            doubleOrNull localVolFallback = Null<Real>());
    FxPairMarket market() const;
    Real notional() const;
};

%shared_ptr(FxFrozenLocalVolVanillaPricer)
class FxFrozenLocalVolVanillaPricer : public FxLocalVolVanillaPricer {
  public:
    FxFrozenLocalVolVanillaPricer(const VanillaOption& option,
                                  FxPairMarket market,
                                  Real notional = 1.0e6,
                                  Size tGrid = 100,
                                  Size xGrid = 100,
                                  doubleOrNull localVolFallback = Null<Real>(),
                                  Size timePoints = 25,
                                  Size strikePoints = 50,
                                  Real strikeSpread = 3.5);
};

// the second derivatives not computed are QL_NULL_REAL; find gives None for no such change
struct FxSensitivities {
    std::vector<std::string> names;
    Real value;
    Array first;
    Matrix second;
    %extend {
        intOrNull find(const std::string& name) const {
            const Size i = self->find(name);
            return i == Null<Size>() ? Null<int>() : static_cast<int>(i);
        }
    }
};

%shared_ptr(FxRiskEngine)
class FxRiskEngine {
  public:
    enum Method { Auto, Analytic, Bumped };
    FxRiskEngine(FxPairMarket market,
                 std::vector<ext::shared_ptr<FxMarketChange> > changes,
                 FxRiskEngine::Method method = FxRiskEngine::Auto);
    FxSensitivities sensitivities(
        const FxPositionPricer& pricer,
        const std::vector<std::pair<Size, Size> >& crossTerms = std::vector<std::pair<Size, Size> >()) const;
    FxPairMarket market() const;
    std::vector<ext::shared_ptr<FxMarketChange> > changes() const;
    std::vector<std::string> names() const;
    FxRiskEngine::Method method() const;
};

// greeks not computed are None
struct FxPremiumAdjustedGreeks {
    doubleOrNull spotDelta;
    doubleOrNull fwdDelta;
    doubleOrNull spotGamma;
    doubleOrNull fwdGamma;
    doubleOrNull vanna;
};

struct FxVanillaGreeks {
    doubleOrNull npv;
    doubleOrNull spotDelta;
    doubleOrNull fwdDelta;
    doubleOrNull spotGamma;
    doubleOrNull fwdGamma;
    doubleOrNull theta;
    doubleOrNull thetaDecay;
    doubleOrNull thetaRollDown;
    doubleOrNull vega;
    doubleOrNull rega;
    doubleOrNull sega;
    doubleOrNull vanna;
    doubleOrNull navva;
    doubleOrNull volga;
    FxPremiumAdjustedGreeks premiumAdjusted;
};

FxVanillaGreeks fxVanillaGreeks(const FxSensitivities& sensitivities,
                                const FxPairMarket& market,
                                const Date& expiry,
                                Real rrScale = 0.001,
                                Real bfScale = 0.001);

std::vector<std::pair<Size, Size> > fxVanillaCrossTerms(const std::vector<std::string>& names);


// the P&L explain along market changes
struct FxPnlExplain {
    std::vector<std::string> names;
    Real startValue;
    Real pathEndValue;
    Real endValue;
    Array sizes;
    Array firstOrder;
    Array secondOrder;
    Matrix cross;
    Real total() const;
    Real explained() const;
    Real residual() const;
    Real expansionResidual() const;
    Real unspannedResidual() const;
};

FxPnlExplain fxPnlExplain(const FxRiskEngine& engine,
                          const FxPositionPricer& pricer,
                          const FxPairMarket& next,
                          const std::vector<std::pair<Size, Size> >& crossTerms);
FxPnlExplain fxPnlExplain(const FxRiskEngine& engine,
                          const FxPositionPricer& pricer,
                          const FxPairMarket& next);

std::vector<std::pair<Size, Size> > fxSpotCrossTerms(const FxRiskEngine& engine);

FxPnlExplain fxPnlExplainByKind(const FxPnlExplain& explain);

%feature("naturalvar", "0");
%typemap(out) const Date&;
%typemap(out) const FxVolQuotes&;
%typemap(out) const FxPremiumAdjustedGreeks&;
%typemap(out) const FxTenorWeighting&;
%typemap(out) const Array&;
%typemap(out) const Matrix&;

#endif
