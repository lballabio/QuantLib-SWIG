
/*
 Copyright (C) 2005, 2006, 2007, 2008 StatPro Italia srl
 Copyright (C) 2009 Joseph Malicki
 Copyright (C) 2018 Matthias Lungwitz
 Copyright (C) 2021 Marcin Rybacki
 Copyright (C) 2026 Kyrylo Protsenko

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

#ifndef quantlib_rate_helpers_i
#define quantlib_rate_helpers_i

%include bonds.i
%include date.i
%include calendars.i
%include daycounters.i
%include futures.i
%include marketelements.i
%include types.i
%include vectors.i
%include swap.i

%{
using QuantLib::RateHelper;
using QuantLib::DepositRateHelper;
using QuantLib::FraRateHelper;
using QuantLib::FuturesRateHelper;
using QuantLib::SwapRateHelper;
using QuantLib::BondHelper;
using QuantLib::FixedRateBondHelper;
using QuantLib::BMASwapRateHelper;
using QuantLib::OISRateHelper;
using QuantLib::FxSwapRateHelper;
using QuantLib::OvernightIndexFutureRateHelper;
using QuantLib::SofrFutureRateHelper;
using QuantLib::ConstNotionalCrossCurrencySwapRateHelper;
using QuantLib::ConstNotionalCrossCurrencyBasisSwapRateHelper;
using QuantLib::MtMCrossCurrencyBasisSwapRateHelper;
using QuantLib::IborIborBasisSwapRateHelper;
using QuantLib::OvernightIborBasisSwapRateHelper;
using QuantLib::OvernightOvernightBasisSwapRateHelper;
using QuantLib::OvernightIndexedFundingRateHelper;
using QuantLib::MultipleResetsSwapRateHelper;
using QuantLib::ImpliedQuoteSensitivities;
using QuantLib::TermStructure;
%}

%shared_ptr(RateHelper)
class RateHelper : public Observable {
  public:
    const Handle<Quote>& quote() const;
    Date latestDate() const;
	Date earliestDate() const;
	Date maturityDate() const;
	Date latestRelevantDate() const;
	Date pillarDate() const;
	Real impliedQuote() const;
	Real quoteError() const;
    /*! Implied-quote sensitivities to the bootstrapped discount factors as
        (t, dQ/dP(t)) pairs. Time uses the curve's day counter. An empty result
        triggers numerical differentiation.
    */
    std::vector<std::pair<Time,Real> > impliedQuoteSensitivities() const;
    %extend {
        //! whether analytical quote sensitivities are available
        bool hasAnalyticQuoteSensitivities() {
            return self->impliedQuoteSensitivitiesByCurve().available;
        }
        #if !defined(SWIGR)
        /*! Implied-quote sensitivities to the given curve's discount factors
            as (d, dQ/dP(d)) pairs. An empty result means either no dependency
            or incomplete analytical support. hasCompleteQuoteSensitivities()
            distinguishes the cases.
        */
        std::vector<std::pair<Date,Real> > impliedQuoteSensitivities(
                              const ext::shared_ptr<YieldTermStructure>& curve) {
            QL_REQUIRE(curve, "null curve");
            ImpliedQuoteSensitivities s = self->impliedQuoteSensitivitiesByCurve();
            const TermStructure* id = curve.get();
            if (!s.available || s.incomplete.count(id) != 0)
                return {};
            auto i = s.sensitivities.find(id);
            if (i == s.sensitivities.end())
                return {};
            return i->second;
        }
        #endif
        //! whether all contributions from the curve are analytical
        bool hasCompleteQuoteSensitivities(
                              const ext::shared_ptr<YieldTermStructure>& curve) {
            QL_REQUIRE(curve, "null curve");
            ImpliedQuoteSensitivities s = self->impliedQuoteSensitivitiesByCurve();
            return s.available &&
                   s.incomplete.count(static_cast<const TermStructure*>(curve.get())) == 0;
        }
    }
  private:
    RateHelper();
};

%shared_ptr(DepositRateHelper)
class DepositRateHelper : public RateHelper {
  public:
    DepositRateHelper(
            const Handle<Quote>& rate,
            const Period& tenor,
            Natural fixingDays,
            const Calendar& calendar,
            BusinessDayConvention convention,
            bool endOfMonth,
            const DayCounter& dayCounter);
    DepositRateHelper(
            Rate rate,
            const Period& tenor,
            Natural fixingDays,
            const Calendar& calendar,
            BusinessDayConvention convention,
            bool endOfMonth,
            const DayCounter& dayCounter);
    DepositRateHelper(const Handle<Quote>& rate,
                         const ext::shared_ptr<IborIndex>& index);
    DepositRateHelper(Rate rate,
                         const ext::shared_ptr<IborIndex>& index);
    DepositRateHelper(const Handle<Quote>& rate,
                      Date fixingDate,
                      const ext::shared_ptr<IborIndex>& index);
};

%shared_ptr(FraRateHelper)
class FraRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") forDates;
    #endif
  public:
    FraRateHelper(
            const Handle<Quote>& rate,
            Natural monthsToStart,
            Natural monthsToEnd,
            Natural fixingDays,
            const Calendar& calendar,
            BusinessDayConvention convention,
            bool endOfMonth,
            const DayCounter& dayCounter,
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(),
            bool useIndexedCoupon = true);
    FraRateHelper(
            Rate rate,
            Natural monthsToStart,
            Natural monthsToEnd,
            Natural fixingDays,
            const Calendar& calendar,
            BusinessDayConvention convention,
            bool endOfMonth,
            const DayCounter& dayCounter,
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(),
            bool useIndexedCoupon = true);
    FraRateHelper(const Handle<Quote>& rate,
                  Natural monthsToStart,
                  const ext::shared_ptr<IborIndex>& index,
                  Pillar::Choice pillar = Pillar::LastRelevantDate,
                  Date customPillarDate = Date(),
                  bool useIndexedCoupon = true);
    FraRateHelper(Rate rate,
                  Natural monthsToStart,
                  const ext::shared_ptr<IborIndex>& index,
                  Pillar::Choice pillar = Pillar::LastRelevantDate,
                  Date customPillarDate = Date(),
                  bool useIndexedCoupon = true);
    FraRateHelper(const Handle<Quote>& rate,
                  Natural immOffsetStart,
                  Natural immOffsetEnd,
                  const ext::shared_ptr<IborIndex>& iborIndex,
                  Pillar::Choice pillar = Pillar::LastRelevantDate,
                  Date customPillarDate = Date(),
                  bool useIndexedCoupon = true);
    FraRateHelper(Rate rate,
                  Natural immOffsetStart,
                  Natural immOffsetEnd,
                  const ext::shared_ptr<IborIndex>& iborIndex,
                  Pillar::Choice pillar = Pillar::LastRelevantDate,
                  Date customPillarDate = Date(),
                  bool useIndexedCoupon = true);
    FraRateHelper(Rate rate,
                  Period periodToStart,
                  const ext::shared_ptr<IborIndex>& iborIndex,
                  Pillar::Choice pillar = Pillar::LastRelevantDate,
                  Date customPillarDate = Date(),
                  bool useIndexedCoupon = true);
    FraRateHelper(const Handle<Quote>& rate,
                  Period periodToStart,
                  const ext::shared_ptr<IborIndex>& iborIndex,
                  Pillar::Choice pillar = Pillar::LastRelevantDate,
                  Date customPillarDate = Date(),
                  bool useIndexedCoupon = true);
    %extend {
        static ext::shared_ptr<FraRateHelper> forDates(
                const Handle<Quote>& rate,
                Date startDate,
                Date endDate,
                const ext::shared_ptr<IborIndex>& index,
                Pillar::Choice pillar = Pillar::LastRelevantDate,
                Date customPillarDate = Date(),
                bool useIndexedCoupon = true) {
            return ext::make_shared<FraRateHelper>(
                rate, startDate, endDate, index, pillar, customPillarDate, useIndexedCoupon);
        }
    }
};

%shared_ptr(FuturesRateHelper)
class FuturesRateHelper : public RateHelper {
  public:
    FuturesRateHelper(
            const Handle<Quote>& price,
            const Date& iborStartDate,
            Natural nMonths,
            const Calendar& calendar,
            BusinessDayConvention convention,
            bool endOfMonth,
            const DayCounter& dayCounter,
            const Handle<Quote>& convexityAdjustment = Handle<Quote>(),
            Futures::Type type = Futures::IMM);
    FuturesRateHelper(
            Real price,
            const Date& iborStartDate,
            Natural nMonths,
            const Calendar& calendar,
            BusinessDayConvention convention,
            bool endOfMonth,
            const DayCounter& dayCounter,
            Rate convexityAdjustment = 0.0,
            Futures::Type type = Futures::IMM);
    FuturesRateHelper(
            const Handle<Quote>& price,
            const Date& iborStartDate,
            const Date& iborEndDate,
            const DayCounter& dayCounter,
            const Handle<Quote>& convexityAdjustment = Handle<Quote>(),
            Futures::Type type = Futures::IMM);
    FuturesRateHelper(
            Real price,
            const Date& iborStartDate,
            const Date& iborEndDate,
            const DayCounter& dayCounter,
            Rate convexityAdjustment = 0.0,
            Futures::Type type = Futures::IMM);
    FuturesRateHelper(
            const Handle<Quote>& price,
            const Date& iborStartDate,
            const ext::shared_ptr<IborIndex>& index,
            const Handle<Quote>& convexityAdjustment = Handle<Quote>(),
            Futures::Type type = Futures::IMM);
    FuturesRateHelper(
            Real price,
            const Date& iborStartDate,
            const ext::shared_ptr<IborIndex>& index,
            Real convexityAdjustment = 0.0,
            Futures::Type type = Futures::IMM);

    Real convexityAdjustment() const;
};

%shared_ptr(SwapRateHelper)
class SwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") forDates;
    #endif
  public:
    SwapRateHelper(
            const Handle<Quote>& rate,
            const Period& tenor,
            const Calendar& calendar,
            Frequency fixedFrequency,
            BusinessDayConvention fixedConvention,
            const DayCounter& fixedDayCount,
            const ext::shared_ptr<IborIndex>& index,
            const Handle<Quote>& spread = {},
            const Period& fwdStart = 0*Days,
            const Handle<YieldTermStructure>& discountingCurve = {},
            Natural settlementDays = Null<Natural>(),
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(),
            bool endOfMonth = false,
            std::optional<bool> withIndexedCoupons = std::nullopt,
            std::optional<BusinessDayConvention> floatConvention = std::nullopt,
            const ext::shared_ptr<FloatingRateCouponPricer>& couponPricer = {},
            DateGeneration::Rule rule = DateGeneration::Backward,
            std::optional<Period> floatTenor = std::nullopt
    );
    SwapRateHelper(
            Rate rate,
            const Period& tenor,
            const Calendar& calendar,
            Frequency fixedFrequency,
            BusinessDayConvention fixedConvention,
            const DayCounter& fixedDayCount,
            const ext::shared_ptr<IborIndex>& index,
            const Handle<Quote>& spread = {},
            const Period& fwdStart = 0*Days,
            const Handle<YieldTermStructure>& discountingCurve = {},
            Natural settlementDays = Null<Natural>(),
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(),
            bool endOfMonth = false,
            std::optional<bool> withIndexedCoupons = std::nullopt,
            std::optional<BusinessDayConvention> floatConvention = std::nullopt,
            const ext::shared_ptr<FloatingRateCouponPricer>& couponPricer = {},
            DateGeneration::Rule rule = DateGeneration::Backward,
            std::optional<Period> floatTenor = std::nullopt
    );
    SwapRateHelper(
            const Handle<Quote>& rate,
            const ext::shared_ptr<SwapIndex>& index,
            const Handle<Quote>& spread = Handle<Quote>(),
            const Period& fwdStart = 0*Days,
            const Handle<YieldTermStructure>& discountingCurve = {},
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(),
            bool endOfMonth = false,
            std::optional<bool> withIndexedCoupons = std::nullopt,
            const ext::shared_ptr<FloatingRateCouponPricer>& couponPricer = {},
            DateGeneration::Rule rule = DateGeneration::Backward);
    SwapRateHelper(
            Rate rate,
            const ext::shared_ptr<SwapIndex>& index,
            const Handle<Quote>& spread = Handle<Quote>(),
            const Period& fwdStart = 0*Days,
            const Handle<YieldTermStructure>& discountingCurve = {},
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(),
            bool endOfMonth = false,
            std::optional<bool> withIndexedCoupons = std::nullopt,
            const ext::shared_ptr<FloatingRateCouponPricer>& couponPricer = {},
            DateGeneration::Rule rule = DateGeneration::Backward);
    %extend {
        static ext::shared_ptr<SwapRateHelper> forDates(
                const Handle<Quote>& rate,
                const Date& startDate,
                const Date& endDate,
                Calendar calendar,
                Frequency fixedFrequency,
                BusinessDayConvention fixedConvention,
                const DayCounter& fixedDayCount,
                const ext::shared_ptr<IborIndex>& index,
                const Handle<Quote>& spread = {},
                const Handle<YieldTermStructure>& discountingCurve = {},
                Pillar::Choice pillar = Pillar::LastRelevantDate,
                Date customPillarDate = Date(),
                bool endOfMonth = false,
                std::optional<bool> withIndexedCoupons = std::nullopt,
                std::optional<BusinessDayConvention> floatConvention = std::nullopt,
                const ext::shared_ptr<FloatingRateCouponPricer>& couponPricer = {},
                DateGeneration::Rule rule = DateGeneration::Backward,
                std::optional<Period> floatTenor = std::nullopt
        ) {
            return ext::make_shared<SwapRateHelper>(
                rate, startDate, endDate, std::move(calendar), fixedFrequency,
                fixedConvention, fixedDayCount, index, spread, discountingCurve,
                pillar, customPillarDate, endOfMonth, withIndexedCoupons,
                floatConvention, couponPricer, rule, floatTenor);
        }
    }
    Spread spread();
    ext::shared_ptr<VanillaSwap> swap();
};

%shared_ptr(BMASwapRateHelper)
class BMASwapRateHelper : public RateHelper {
  public:
    BMASwapRateHelper(
            const Handle<Quote>& liborFraction,
            const Period& tenor,
            Natural settlementDays,
            const Calendar& calendar,
            const Period& bmaPeriod,
            BusinessDayConvention bmaConvention,
            const DayCounter& bmaDayCount,
            const ext::shared_ptr<BMAIndex>& bmaIndex,
            const ext::shared_ptr<IborIndex>& index);

    ext::shared_ptr<BMASwap> swap() const;
};

%shared_ptr(BondHelper)
class BondHelper : public RateHelper {
  public:
    BondHelper(const Handle<Quote>& cleanPrice,
               const ext::shared_ptr<Bond>& bond,
               BondPrice::Type priceType = BondPrice::Clean);

    ext::shared_ptr<Bond> bond();
};

%shared_ptr(FixedRateBondHelper)
class FixedRateBondHelper : public BondHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") FixedRateBondHelper;
    #endif
  public:
    FixedRateBondHelper(
                  const Handle<Quote>& cleanPrice,
                  Size settlementDays,
                  Real faceAmount,
                  const Schedule& schedule,
                  const std::vector<Rate>& coupons,
                  const DayCounter& paymentDayCounter,
                  BusinessDayConvention paymentConvention = Following,
                  Real redemption = 100.0,
                  const Date& issueDate = Date(),
                  const Calendar& paymentCalendar = Calendar(),
                  const Period& exCouponPeriod = Period(),
                  const Calendar& exCouponCalendar = Calendar(),
                  BusinessDayConvention exCouponConvention = Unadjusted,
                  bool exCouponEndOfMonth = false,
                  BondPrice::Type priceType = BondPrice::Clean);
};


%shared_ptr(OISRateHelper)
class OISRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") OISRateHelper;
    %feature("kwargs") forDates;
    #endif
  public:
    #if defined(SWIGPYTHON)
    OISRateHelper(
            Natural settlementDays,
            const Period& tenor,
            const std::variant<Real, Handle<Quote>>& rate,
            const ext::shared_ptr<OvernightIndex>& index,
            const Handle<YieldTermStructure>& discountingCurve = {},
            bool telescopicValueDates = false,
            Integer paymentLag = 0,
            BusinessDayConvention paymentConvention = Following,
            Frequency paymentFrequency = Annual,
            const Calendar& paymentCalendar = Calendar(),
            const Period& forwardStart = 0 * Days,
            const Spread overnightSpread = 0.0,
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(),
            RateAveraging::Type averagingMethod = RateAveraging::Compound,
            std::optional<bool> endOfMonth = std::nullopt,
            std::optional<Frequency> fixedPaymentFrequency = std::nullopt,
            const Calendar& fixedCalendar = Calendar(),
            Natural lookbackDays = Null<Natural>(),
            Natural lockoutDays = 0,
            bool applyObservationShift = false,
            const ext::shared_ptr<FloatingRateCouponPricer>& pricer = {},
            DateGeneration::Rule rule = DateGeneration::Backward,
            const Calendar& overnightCalendar = Calendar(),
            BusinessDayConvention convention = ModifiedFollowing,
            const DayCounter& fixedDayCount = DayCounter());
    %extend {
        static ext::shared_ptr<OISRateHelper> forDates(
                const Date& startDate,
                const Date& endDate,
                const std::variant<Real, Handle<Quote>>& rate,
                const ext::shared_ptr<OvernightIndex>& index,
                const Handle<YieldTermStructure>& discountingCurve = {},
                bool telescopicValueDates = false,
                Integer paymentLag = 0,
                BusinessDayConvention paymentConvention = Following,
                Frequency paymentFrequency = Annual,
                const Calendar& paymentCalendar = Calendar(),
                Spread overnightSpread = 0.0,
                Pillar::Choice pillar = Pillar::LastRelevantDate,
                Date customPillarDate = Date(),
                RateAveraging::Type averagingMethod = RateAveraging::Compound,
                std::optional<bool> endOfMonth = std::nullopt,
                std::optional<Frequency> fixedPaymentFrequency = std::nullopt,
                const Calendar& fixedCalendar = Calendar(),
                Natural lookbackDays = Null<Natural>(),
                Natural lockoutDays = 0,
                bool applyObservationShift = false,
                const ext::shared_ptr<FloatingRateCouponPricer>& pricer = {},
                DateGeneration::Rule rule = DateGeneration::Backward,
                const Calendar& overnightCalendar = Calendar(),
                BusinessDayConvention convention = ModifiedFollowing,
                const DayCounter& fixedDayCount = DayCounter()) {
            return ext::make_shared<OISRateHelper>(
                startDate, endDate, rate, index, discountingCurve,
                telescopicValueDates, paymentLag, paymentConvention, paymentFrequency,
                paymentCalendar, overnightSpread, pillar, customPillarDate, averagingMethod,
                endOfMonth, fixedPaymentFrequency, fixedCalendar, lookbackDays, lockoutDays,
                applyObservationShift, pricer, rule, overnightCalendar, convention,
                fixedDayCount);
        }
    }
    #else
    OISRateHelper(
            Natural settlementDays,
            const Period& tenor,
            const Handle<Quote>& rate,
            const ext::shared_ptr<OvernightIndex>& index,
            const Handle<YieldTermStructure>& discountingCurve = {},
            bool telescopicValueDates = false,
            Integer paymentLag = 0,
            BusinessDayConvention paymentConvention = Following,
            Frequency paymentFrequency = Annual,
            const Calendar& paymentCalendar = Calendar(),
            const Period& forwardStart = 0 * Days, 
            const Spread overnightSpread = 0.0,
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            Date customPillarDate = Date(), 
            RateAveraging::Type averagingMethod = RateAveraging::Compound,
            std::optional<bool> endOfMonth = std::nullopt,
            std::optional<Frequency> fixedPaymentFrequency = std::nullopt,
            const Calendar& fixedCalendar = Calendar(),
            Natural lookbackDays = Null<Natural>(),
            Natural lockoutDays = 0,
            bool applyObservationShift = false,
            const ext::shared_ptr<FloatingRateCouponPricer>& pricer = {},
            DateGeneration::Rule rule = DateGeneration::Backward,
            const Calendar& overnightCalendar = Calendar(),
            BusinessDayConvention convention = ModifiedFollowing,
            const DayCounter& fixedDayCount = DayCounter());
    %extend {
        static ext::shared_ptr<OISRateHelper> forDates(
                const Date& startDate,
                const Date& endDate,
                const Handle<Quote>& rate,
                const ext::shared_ptr<OvernightIndex>& index,
                const Handle<YieldTermStructure>& discountingCurve = {},
                bool telescopicValueDates = false,
                Integer paymentLag = 0,
                BusinessDayConvention paymentConvention = Following,
                Frequency paymentFrequency = Annual,
                const Calendar& paymentCalendar = Calendar(),
                Spread overnightSpread = 0.0,
                Pillar::Choice pillar = Pillar::LastRelevantDate,
                Date customPillarDate = Date(),
                RateAveraging::Type averagingMethod = RateAveraging::Compound,
                std::optional<bool> endOfMonth = std::nullopt,
                std::optional<Frequency> fixedPaymentFrequency = std::nullopt,
                const Calendar& fixedCalendar = Calendar(),
                Natural lookbackDays = Null<Natural>(),
                Natural lockoutDays = 0,
                bool applyObservationShift = false,
                const ext::shared_ptr<FloatingRateCouponPricer>& pricer = {},
                DateGeneration::Rule rule = DateGeneration::Backward,
                const Calendar& overnightCalendar = Calendar(),
                BusinessDayConvention convention = ModifiedFollowing,
                const DayCounter& fixedDayCount = DayCounter()) {
            return ext::make_shared<OISRateHelper>(
                startDate, endDate, rate, index, discountingCurve,
                telescopicValueDates, paymentLag, paymentConvention, paymentFrequency,
                paymentCalendar, overnightSpread, pillar, customPillarDate, averagingMethod,
                endOfMonth, fixedPaymentFrequency, fixedCalendar, lookbackDays, lockoutDays,
                applyObservationShift, pricer, rule, overnightCalendar, convention,
                fixedDayCount);
        }
    }
    #endif
    ext::shared_ptr<OvernightIndexedSwap> swap();
};

%shared_ptr(FxSwapRateHelper)
class FxSwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") FxSwapRateHelper;
    %feature("kwargs") forDates;
    #endif
  public:
    FxSwapRateHelper(
            const Handle<Quote>& fwdPoint,
            const Handle<Quote>& spotFx,
            const Period& tenor,
            Natural fixingDays,
            const Calendar& calendar,
            BusinessDayConvention convention,
            bool endOfMonth,
            bool isFxBaseCurrencyCollateralCurrency,
            const Handle<YieldTermStructure>& collateralCurve,
            const Calendar& tradingCalendar = Calendar());
    %extend {
        static ext::shared_ptr<FxSwapRateHelper> forDates(
                const Handle<Quote>& fwdPoint,
                const Handle<Quote>& spotFx,
                const Date& startDate,
                const Date& endDate,
                bool isFxBaseCurrencyCollateralCurrency,
                const Handle<YieldTermStructure>& collateralCurve) {
            return ext::make_shared<FxSwapRateHelper>(
                fwdPoint, spotFx, startDate, endDate, isFxBaseCurrencyCollateralCurrency,
                collateralCurve);
        }
    }
    Real spot() const;
    Period tenor() const;
    Natural fixingDays() const;
    Calendar calendar() const;
    BusinessDayConvention businessDayConvention() const;
    bool endOfMonth() const;
    bool isFxBaseCurrencyCollateralCurrency() const;
    Calendar tradingCalendar() const;
    Calendar adjustmentCalendar() const;
};

%shared_ptr(OvernightIndexFutureRateHelper)
class OvernightIndexFutureRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") OvernightIndexFutureRateHelper;
    #endif
  public:
    OvernightIndexFutureRateHelper(
            const Handle<Quote>& price,
            const Date& valueDate,
            const Date& maturityDate,
            const ext::shared_ptr<OvernightIndex>& index,
            const Handle<Quote>& convexityAdjustment = Handle<Quote>(), 
            RateAveraging::Type averagingMethod = RateAveraging::Compound,
            Pillar::Choice pillar = Pillar::LastRelevantDate,
            const Date& customPillarDate = Date());

    Real convexityAdjustment() const;
    ext::shared_ptr<OvernightIndexFuture> future() const;
};

%shared_ptr(SofrFutureRateHelper)
class SofrFutureRateHelper : public OvernightIndexFutureRateHelper {
    #if defined(SWIGPYTHON)
    %feature("kwargs") SofrFutureRateHelper;
    #endif
  public:
    #if defined(SWIGPYTHON)
    SofrFutureRateHelper(const std::variant<Real, Handle<Quote>>& price,
                         Month referenceMonth,
                         Year referenceYear,
                         Frequency referenceFreq,
                         const std::variant<Real, Handle<Quote>>& convexityAdjustment = 0.0,
                         Pillar::Choice pillar = Pillar::LastRelevantDate,
                         const Date& customPillarDate = Date());
    #else
    SofrFutureRateHelper(const Handle<Quote>& price,
                         Month referenceMonth,
                         Year referenceYear,
                         Frequency referenceFreq,
                         const Handle<Quote>& convexityAdjustment = {},
                         Pillar::Choice pillar = Pillar::LastRelevantDate,
                         const Date& customPillarDate = Date());

    SofrFutureRateHelper(Real price,
                         Month referenceMonth,
                         Year referenceYear,
                         Frequency referenceFreq,
                         Real convexityAdjustment = 0.0,
                         Pillar::Choice pillar = Pillar::LastRelevantDate,
                         const Date& customPillarDate = Date());
    #endif
};

%shared_ptr(ConstNotionalCrossCurrencySwapRateHelper)
class ConstNotionalCrossCurrencySwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") ConstNotionalCrossCurrencySwapRateHelper;
    #endif
  public:
    ConstNotionalCrossCurrencySwapRateHelper(const Handle<Quote>& fixedRate,
                                             const Period& tenor,
                                             Natural fixingDays,
                                             Calendar calendar,
                                             BusinessDayConvention convention,
                                             bool endOfMonth,
                                             Frequency fixedFrequency,
                                             const DayCounter& fixedDayCount,
                                             ext::shared_ptr<IborIndex> floatIndex,
                                             Handle<YieldTermStructure> collateralCurve,
                                             bool collateralOnFixedLeg,
                                             Integer paymentLag = 0,
                                             std::optional<bool> useIndexedCoupons = std::nullopt,
                                             std::optional<Frequency> floatPaymentFrequency = std::nullopt,
                                             StubIndexSelection floatStubIndexSelection = StubIndexSelection());
    const ext::shared_ptr<ConstNotionalCrossCurrencyFixedVsFloatingSwap>& swap() const;
};

%shared_ptr(ConstNotionalCrossCurrencyBasisSwapRateHelper)
class ConstNotionalCrossCurrencyBasisSwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") ConstNotionalCrossCurrencyBasisSwapRateHelper;
    #endif
  public:
    ConstNotionalCrossCurrencyBasisSwapRateHelper(const Handle<Quote>& basis,
                                                  const Period& tenor,
                                                  Natural fixingDays,
                                                  Calendar calendar,
                                                  BusinessDayConvention convention,
                                                  bool endOfMonth,
                                                  ext::shared_ptr<IborIndex> baseCurrencyIndex,
                                                  ext::shared_ptr<IborIndex> quoteCurrencyIndex,
                                                  Handle<YieldTermStructure> collateralCurve,
                                                  bool isFxBaseCurrencyCollateralCurrency,
                                                  bool isBasisOnFxBaseCurrencyLeg,
                                                  Frequency paymentFrequency = NoFrequency,
                                                  Integer paymentLag = 0,
                                                  Frequency quoteCurrencyPaymentFrequency = NoFrequency,
                                                  std::optional<bool> useIndexedCoupons = std::nullopt,
                                                  bool paymentLagOnNotionalExchanges = false,
                                                  StubIndexSelection baseStubIndexSelection = StubIndexSelection(),
                                                  StubIndexSelection quoteStubIndexSelection = StubIndexSelection());
    const ext::shared_ptr<ConstNotionalCrossCurrencyBasisSwap>& swap() const;
};

%shared_ptr(MtMCrossCurrencyBasisSwapRateHelper)
class MtMCrossCurrencyBasisSwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") MtMCrossCurrencyBasisSwapRateHelper;
    #endif
  public:
    MtMCrossCurrencyBasisSwapRateHelper(const Handle<Quote>& basis,
                                        const Period& tenor,
                                        Natural fixingDays,
                                        Calendar calendar,
                                        BusinessDayConvention convention,
                                        bool endOfMonth,
                                        ext::shared_ptr<IborIndex> baseCurrencyIndex,
                                        ext::shared_ptr<IborIndex> quoteCurrencyIndex,
                                        Handle<YieldTermStructure> collateralCurve,
                                        bool isFxBaseCurrencyCollateralCurrency,
                                        bool isBasisOnFxBaseCurrencyLeg,
                                        bool isFxBaseCurrencyLegResettable,
                                        Frequency paymentFrequency = NoFrequency,
                                        Integer paymentLag = 0,
                                        Frequency quoteCurrencyPaymentFrequency = NoFrequency,
                                        Natural fxResetFixingDays = 0,
                                        Calendar fxResetFixingCalendar = Calendar(),
                                        std::optional<bool> useIndexedCoupons = std::nullopt,
                                        StubIndexSelection baseStubIndexSelection = StubIndexSelection(),
                                        StubIndexSelection quoteStubIndexSelection = StubIndexSelection());
    const ext::shared_ptr<MtMCrossCurrencyBasisSwap>& swap() const;
    Natural fxResetFixingDays() const;
    const Calendar& fxResetFixingCalendar() const;
};

%shared_ptr(IborIborBasisSwapRateHelper)
class IborIborBasisSwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") IborIborBasisSwapRateHelper;
    #endif
  public:
    IborIborBasisSwapRateHelper(const Handle<Quote>& basis,
                                const Period& tenor,
                                Natural settlementDays,
                                Calendar calendar,
                                BusinessDayConvention convention,
                                bool endOfMonth,
                                const ext::shared_ptr<IborIndex>& baseIndex,
                                const ext::shared_ptr<IborIndex>& otherIndex,
                                Handle<YieldTermStructure> discountHandle,
                                bool bootstrapBaseCurve,
                                std::optional<bool> useIndexedCoupons = std::nullopt,
                                DateGeneration::Rule rule = DateGeneration::Backward,
                                Integer paymentLag = 0,
                                StubIndexSelection baseStubIndexSelection = StubIndexSelection(),
                                StubIndexSelection otherStubIndexSelection = StubIndexSelection());
    ext::shared_ptr<Swap> swap();
};

%shared_ptr(OvernightIborBasisSwapRateHelper)
class OvernightIborBasisSwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") OvernightIborBasisSwapRateHelper;
    #endif
  public:
    OvernightIborBasisSwapRateHelper(const Handle<Quote>& basis,
                                     const Period& tenor,
                                     Natural settlementDays,
                                     Calendar calendar,
                                     BusinessDayConvention convention,
                                     bool endOfMonth,
                                     const ext::shared_ptr<OvernightIndex>& baseIndex,
                                     const ext::shared_ptr<IborIndex>& otherIndex,
                                     Handle<YieldTermStructure> discountHandle = {},
                                     bool bootstrapBaseCurve = false,
                                     Integer paymentLag = 0,
                                     std::optional<Frequency> overnightPaymentFrequency = std::nullopt,
                                     std::optional<bool> useIndexedCoupons = std::nullopt,
                                     DateGeneration::Rule rule = DateGeneration::Backward,
                                     RateAveraging::Type averagingMethod = RateAveraging::Compound,
                                     bool telescopicValueDates = false,
                                     bool basisOnIborLeg = false,
                                     StubIndexSelection iborStubIndexSelection = StubIndexSelection());
    ext::shared_ptr<Swap> swap();
};

%shared_ptr(OvernightOvernightBasisSwapRateHelper)
class OvernightOvernightBasisSwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") OvernightOvernightBasisSwapRateHelper;
    #endif
  public:
    OvernightOvernightBasisSwapRateHelper(
        const Handle<Quote>& basis,
        const Period& tenor,
        Natural settlementDays,
        Calendar calendar,
        BusinessDayConvention convention,
        bool endOfMonth,
        const ext::shared_ptr<OvernightIndex>& baseIndex,
        const ext::shared_ptr<OvernightIndex>& otherIndex,
        Handle<YieldTermStructure> discountHandle = {},
        bool bootstrapBaseCurve = false,
        Integer paymentLag = 0,
        Frequency paymentFrequency = Annual,
        RateAveraging::Type baseAveragingMethod = RateAveraging::Compound,
        RateAveraging::Type otherAveragingMethod = RateAveraging::Compound,
        bool telescopicValueDates = false);
    ext::shared_ptr<Swap> swap();
};

%shared_ptr(OvernightIndexedFundingRateHelper)
class OvernightIndexedFundingRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") OvernightIndexedFundingRateHelper;
    %feature("kwargs") forDates;
    #endif
  public:
    #if defined(SWIGPYTHON)
    OvernightIndexedFundingRateHelper(
        const std::variant<Real, Handle<Quote>>& margin,
        const Period& tenor,
        Natural settlementDays,
        Calendar calendar,
        BusinessDayConvention convention,
        bool endOfMonth,
        const ext::shared_ptr<OvernightIndex>& overnightIndex,
        const Period& paymentTenor,
        DayCounter paymentDayCounter,
        Integer paymentLag = 0,
        bool telescopicValueDates = false,
        DateGeneration::Rule rule = DateGeneration::Backward,
        Pillar::Choice pillar = Pillar::LastRelevantDate,
        Date customPillarDate = Date());
    %extend {
        static ext::shared_ptr<OvernightIndexedFundingRateHelper> forDates(
                const std::variant<Real, Handle<Quote>>& margin,
                const Date& startDate,
                const Date& endDate,
                Calendar calendar,
                BusinessDayConvention convention,
                bool endOfMonth,
                const ext::shared_ptr<OvernightIndex>& overnightIndex,
                const Period& paymentTenor,
                DayCounter paymentDayCounter,
                Integer paymentLag = 0,
                bool telescopicValueDates = false,
                DateGeneration::Rule rule = DateGeneration::Backward,
                Pillar::Choice pillar = Pillar::LastRelevantDate,
                Date customPillarDate = Date()) {
            return ext::make_shared<OvernightIndexedFundingRateHelper>(
                margin, startDate, endDate, calendar, convention, endOfMonth,
                overnightIndex, paymentTenor, paymentDayCounter, paymentLag,
                telescopicValueDates, rule, pillar, customPillarDate);
        }
    }
    #else
    OvernightIndexedFundingRateHelper(
        const Handle<Quote>& margin,
        const Period& tenor,
        Natural settlementDays,
        Calendar calendar,
        BusinessDayConvention convention,
        bool endOfMonth,
        const ext::shared_ptr<OvernightIndex>& overnightIndex,
        const Period& paymentTenor,
        DayCounter paymentDayCounter,
        Integer paymentLag = 0,
        bool telescopicValueDates = false,
        DateGeneration::Rule rule = DateGeneration::Backward,
        Pillar::Choice pillar = Pillar::LastRelevantDate,
        Date customPillarDate = Date());
    %extend {
        static ext::shared_ptr<OvernightIndexedFundingRateHelper> forDates(
                const Handle<Quote>& margin,
                const Date& startDate,
                const Date& endDate,
                Calendar calendar,
                BusinessDayConvention convention,
                bool endOfMonth,
                const ext::shared_ptr<OvernightIndex>& overnightIndex,
                const Period& paymentTenor,
                DayCounter paymentDayCounter,
                Integer paymentLag = 0,
                bool telescopicValueDates = false,
                DateGeneration::Rule rule = DateGeneration::Backward,
                Pillar::Choice pillar = Pillar::LastRelevantDate,
                Date customPillarDate = Date()) {
            return ext::make_shared<OvernightIndexedFundingRateHelper>(
                margin, startDate, endDate, calendar, convention, endOfMonth,
                overnightIndex, paymentTenor, paymentDayCounter, paymentLag,
                telescopicValueDates, rule, pillar, customPillarDate);
        }
    }
    #endif
    ext::shared_ptr<Swap> swap();
};

%shared_ptr(MultipleResetsSwapRateHelper)
class MultipleResetsSwapRateHelper : public RateHelper {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") MultipleResetsSwapRateHelper;
    #endif
  public:
    MultipleResetsSwapRateHelper(
        Natural settlementDays,
        const Period& tenor,
        const std::variant<Rate, Handle<Quote>>& fixedRate,
        const ext::shared_ptr<IborIndex>& iborIndex,
        Size resetsPerCoupon,
        Handle<YieldTermStructure> discountingCurve = {},
        RateAveraging::Type averagingMethod = RateAveraging::Compound,
        Spread spread = 0.0,
        Frequency fixedFrequency = NoFrequency,
        DayCounter fixedDayCount = DayCounter(),
        BusinessDayConvention fixedConvention = ModifiedFollowing);

    ext::shared_ptr<MultipleResetsSwap> swap() const;
};


// allow use of RateHelper vectors
#if defined(SWIGCSHARP)
SWIG_STD_VECTOR_ENHANCED( ext::shared_ptr<RateHelper> )
#endif
namespace std {
    %template(RateHelperVector) vector<ext::shared_ptr<RateHelper> >;
}

// allow use of RateHelper vectors
#if defined(SWIGCSHARP)
SWIG_STD_VECTOR_ENHANCED( ext::shared_ptr<BondHelper> )
#endif
namespace std {
    %template(BondHelperVector) vector<ext::shared_ptr<BondHelper> >;
}

%inline %{
    const ext::shared_ptr<DepositRateHelper> as_depositratehelper(const ext::shared_ptr<RateHelper> helper) {
        return ext::dynamic_pointer_cast<DepositRateHelper>(helper);
    }
	const ext::shared_ptr<FraRateHelper> as_fraratehelper(const ext::shared_ptr<RateHelper> helper) {
        return ext::dynamic_pointer_cast<FraRateHelper>(helper);
    }
    const ext::shared_ptr<SwapRateHelper> as_swapratehelper(const ext::shared_ptr<RateHelper> helper) {
        return ext::dynamic_pointer_cast<SwapRateHelper>(helper);
    }
    const ext::shared_ptr<OISRateHelper> as_oisratehelper(const ext::shared_ptr<RateHelper> helper) {
        return ext::dynamic_pointer_cast<OISRateHelper>(helper);
    }
    const ext::shared_ptr<ConstNotionalCrossCurrencyBasisSwapRateHelper> as_constnotionalcrosscurrencybasisswapratehelper(
            const ext::shared_ptr<RateHelper> helper) {
        return ext::dynamic_pointer_cast<ConstNotionalCrossCurrencyBasisSwapRateHelper>(helper);
    }
    const ext::shared_ptr<MtMCrossCurrencyBasisSwapRateHelper> as_mtmcrosscurrencybasisswapratehelper(
            const ext::shared_ptr<RateHelper> helper) {
        return ext::dynamic_pointer_cast<MtMCrossCurrencyBasisSwapRateHelper>(helper);
    }
%}

#endif
