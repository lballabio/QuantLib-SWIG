/*
 Copyright (C) 2000, 2001, 2002, 2003 RiskMap srl
 Copyright (C) 2007 StatPro Italia srl
 Copyright (C) 2011 Lluis Pujol Bajador
 Copyright (C) 2015 Gouthaman Balaraman
 Copyright (C) 2016 Peter Caspers
 Copyright (C) 2017, 2018, 2019 Matthias Lungwitz
 Copyright (C) 2018 Matthias Groncki
 Copyright (C) 2023 Marcin Rybacki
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

#ifndef quantlib_swap_i
#define quantlib_swap_i

%include instruments.i
%include termstructures.i
%include cashflows.i
%include timebasket.i
%include indexes.i
%include bonds.i
%include currencies.i

%{
using QuantLib::Swap;
using QuantLib::FixedVsFloatingSwap;
using QuantLib::VanillaSwap;
using QuantLib::MakeVanillaSwap;
using QuantLib::NonstandardSwap;
using QuantLib::DiscountingSwapEngine;
using QuantLib::FloatFloatSwap;
using QuantLib::OvernightIndexedSwap;
using QuantLib::MakeOIS;
using QuantLib::MultipleResetsSwap;
using QuantLib::MakeMultipleResetsSwap;
using QuantLib::ZeroCouponSwap;
using QuantLib::BMASwap;
using QuantLib::EquityTotalReturnSwap;
using QuantLib::simplifyNotificationGraph;
%}

%shared_ptr(Swap)
class Swap : public Instrument {
    %warnfilter(509) Swap;
  public:
    enum Type { Receiver = -1, Payer = 1 };
    Swap(const std::vector<ext::shared_ptr<CashFlow> >& firstLeg,
         const std::vector<ext::shared_ptr<CashFlow> >& secondLeg);
    Swap(const std::vector<Leg>& legs,
         const std::vector<bool>& payer);
    Size numberOfLegs() const;
    Date startDate() const;
    Date maturityDate() const;
    const Leg & leg(Size i);
    Real legNPV(Size j) const;
    Real legBPS(Size k) const;
    DiscountFactor startDiscounts(Size j) const;
    DiscountFactor endDiscounts(Size j) const;
    DiscountFactor npvDateDiscount() const;
    bool payer(Size j) const;
};

void simplifyNotificationGraph(Swap& swap, bool unregisterCoupons = false);


%shared_ptr(FixedVsFloatingSwap)
class FixedVsFloatingSwap : public Swap {
  private:
    FixedVsFloatingSwap();
  public:
    Type type();
    Real nominal();
    std::vector<Real> nominals();

    std::vector<Real> fixedNominals();
    const Schedule& fixedSchedule();
    Rate fixedRate();
    const DayCounter& fixedDayCount();

    std::vector<Real> floatingNominals();
    const Schedule& floatingSchedule();
    const ext::shared_ptr<IborIndex>& iborIndex();
    Spread spread();
    const DayCounter& floatingDayCount();

    BusinessDayConvention paymentConvention() const;
    Integer paymentLag() const;
    const Calendar& paymentCalendar() const;

    const Leg& fixedLeg();
    const Leg& floatingLeg();

    Real fixedLegBPS();
    Real fixedLegNPV();
    Rate fairRate();

    Real floatingLegBPS();
    Real floatingLegNPV();
    Spread fairSpread();
};

%shared_ptr(VanillaSwap)
class VanillaSwap : public FixedVsFloatingSwap {
  public:
    #if defined(SWIGPYTHON)
    %feature("kwargs") VanillaSwap;
    VanillaSwap(Type type,
                Real nominal,
                const Schedule& fixedSchedule,
                Rate fixedRate,
                const DayCounter& fixedDayCount,
                const Schedule& floatSchedule,
                const ext::shared_ptr<IborIndex>& index,
                Spread spread,
                const DayCounter& floatingDayCount,
                std::optional<BusinessDayConvention> paymentConvention = std::nullopt,
                std::optional<bool> withIndexedCoupons = std::nullopt);
    #else
    %extend {
        VanillaSwap(Type type, Real nominal,
                    const Schedule& fixedSchedule, Rate fixedRate,
                    const DayCounter& fixedDayCount,
                    const Schedule& floatSchedule,
                    const ext::shared_ptr<IborIndex>& index,
                    Spread spread,
                    const DayCounter& floatingDayCount,
                    std::optional<bool> withIndexedCoupons = std::nullopt) {
            // work around the lack of typemap for this argument
            std::optional<BusinessDayConvention> paymentConvention = std::nullopt;

            return new VanillaSwap(type, nominal, fixedSchedule, fixedRate, fixedDayCount,
                                   floatSchedule, index, spread, floatingDayCount,
                                   paymentConvention, withIndexedCoupons);
        }
    }
    #endif
};

#if defined(SWIGPYTHON)
%rename (_MakeVanillaSwap) MakeVanillaSwap;
#endif
class MakeVanillaSwap {
        #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
        %feature("kwargs") MakeVanillaSwap;
        #endif
      public:
        MakeVanillaSwap& receiveFixed(bool flag = true);
        MakeVanillaSwap& withType(Swap::Type type);
        MakeVanillaSwap& withNominal(Real n);

        MakeVanillaSwap& withSettlementDays(Natural settlementDays);
        MakeVanillaSwap& withEffectiveDate(const Date&);
        MakeVanillaSwap& withTerminationDate(const Date&);
        MakeVanillaSwap& withRule(DateGeneration::Rule r);
        MakeVanillaSwap& withPaymentConvention(BusinessDayConvention bdc);

        MakeVanillaSwap& withFixedLegTenor(const Period& t);
        MakeVanillaSwap& withFixedLegCalendar(const Calendar& cal);
        MakeVanillaSwap& withFixedLegConvention(BusinessDayConvention bdc);
        MakeVanillaSwap& withFixedLegTerminationDateConvention(
                                                   BusinessDayConvention bdc);
        MakeVanillaSwap& withFixedLegRule(DateGeneration::Rule r);
        MakeVanillaSwap& withFixedLegEndOfMonth(bool flag = true);
        MakeVanillaSwap& withFixedLegFirstDate(const Date& d);
        MakeVanillaSwap& withFixedLegNextToLastDate(const Date& d);
        MakeVanillaSwap& withFixedLegDayCount(const DayCounter& dc);

        MakeVanillaSwap& withFloatingLegTenor(const Period& t);
        MakeVanillaSwap& withFloatingLegCalendar(const Calendar& cal);
        MakeVanillaSwap& withFloatingLegConvention(BusinessDayConvention bdc);
        MakeVanillaSwap& withFloatingLegTerminationDateConvention(
                                                   BusinessDayConvention bdc);
        MakeVanillaSwap& withFloatingLegRule(DateGeneration::Rule r);
        MakeVanillaSwap& withFloatingLegEndOfMonth(bool flag = true);
        MakeVanillaSwap& withFloatingLegFirstDate(const Date& d);
        MakeVanillaSwap& withFloatingLegNextToLastDate(const Date& d);
        MakeVanillaSwap& withFloatingLegDayCount(const DayCounter& dc);
        MakeVanillaSwap& withFloatingLegSpread(Spread sp);

        MakeVanillaSwap& withMaturityEndOfMonth(bool flag = true);

        MakeVanillaSwap& withDiscountingTermStructure(
                              const Handle<YieldTermStructure>& discountCurve);
        MakeVanillaSwap& withPricingEngine(
                              const ext::shared_ptr<PricingEngine>& engine);

        MakeVanillaSwap& withIndexedCoupons(bool flag = true);
        MakeVanillaSwap& withAtParCoupons(bool flag = true);

        MakeVanillaSwap(const Period& swapTenor,
                        const ext::shared_ptr<IborIndex>& index,
                        doubleOrNull fixedRate = Null<Rate>(),
                        const Period& forwardStart = 0*Days);
        
        %extend {
            ext::shared_ptr<VanillaSwap> makeVanillaSwap() {
                return (ext::shared_ptr<VanillaSwap>)(* $self);
            }
        }
};

#if defined(SWIGPYTHON)
%pythoncode {
_MAKEVANILLA_METHODS = {
    "receiveFixed": "receiveFixed",
    "swapType": "withType",
    "nominal": "withNominal",
    "settlementDays": "withSettlementDays",
    "effectiveDate": "withEffectiveDate",
    "terminationDate": "withTerminationDate",
    "dateGenerationRule": "withRule",
    "paymentConvention": "withPaymentConvention",
    "fixedLegTenor": "withFixedLegTenor",
    "fixedLegCalendar": "withFixedLegCalendar",
    "fixedLegConvention": "withFixedLegConvention",
    "fixedLegTerminationDateConvention": "withFixedLegTerminationDateConvention",
    "fixedLegDateGenRule": "withFixedLegRule",
    "fixedLegEndOfMonth": "withFixedLegEndOfMonth",
    "fixedLegFirstDate": "withFixedLegFirstDate",
    "fixedLegNextToLastDate": "withFixedLegNextToLastDate",
    "fixedLegDayCount": "withFixedLegDayCount",
    "floatingLegTenor": "withFloatingLegTenor",
    "floatingLegCalendar": "withFloatingLegCalendar",
    "floatingLegConvention": "withFloatingLegConvention",
    "floatingLegTerminationDateConvention": "withFloatingLegTerminationDateConvention",
    "floatingLegDateGenRule": "withFloatingLegRule",
    "floatingLegEndOfMonth": "withFloatingLegEndOfMonth",
    "floatingLegFirstDate": "withFloatingLegFirstDate",
    "floatingLegNextToLastDate": "withFloatingLegNextToLastDate",
    "floatingLegDayCount": "withFloatingLegDayCount",
    "floatingLegSpread": "withFloatingLegSpread",
    "discountingTermStructure": "withDiscountingTermStructure",
    "pricingEngine": "withPricingEngine",
    "withIndexedCoupons": "withIndexedCoupons",
    "atParCoupons": "withAtParCoupons",
    "maturityEndOfMonth": "withMaturityEndOfMonth", 
}

def MakeVanillaSwap(swapTenor, iborIndex, fixedRate=None, forwardStart=Period(0, Days), **kwargs):
    mv = _MakeVanillaSwap(swapTenor, iborIndex, fixedRate, forwardStart)
    _apply_kwargs("MakeVanillaSwap", _MAKEVANILLA_METHODS, mv, kwargs)
    return mv.makeVanillaSwap()

def _apply_kwargs(func_name, method_map, mv, attrs):
    for name, value in attrs.items():
        try:
            method = method_map[name]
        except KeyError:
            raise TypeError(f"{func_name}() got an unexpected keyword argument {name!r}") from None
        if value is not None:
            getattr(mv, method)(value)
}
#endif

%shared_ptr(NonstandardSwap)
class NonstandardSwap : public Swap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") NonstandardSwap;
    #endif
  public:
    NonstandardSwap(Type type,
                    const std::vector<Real> &fixedNominal,
                    const std::vector<Real> &floatingNominal,
                    const Schedule &fixedSchedule,
                    const std::vector<Real> &fixedRate,
                    const DayCounter &fixedDayCount,
                    const Schedule &floatSchedule,
                    const ext::shared_ptr<IborIndex> &index,
                    const std::vector<Real> &gearing,
                    const std::vector<Spread> &spread,
                    const DayCounter &floatDayCount,
                    const bool intermediateCapitalExchange = false,
                    const bool finalCapitalExchange = false,
                    BusinessDayConvention paymentConvention = Following,
                    Integer paymentLag = 0,
                    Calendar paymentCalendar = Calendar());
    %extend {
        static ext::shared_ptr<NonstandardSwap> fromSwap(const FixedVsFloatingSwap& swap) {
            return ext::make_shared<NonstandardSwap>(swap);
        }
    }
    // Inspectors
    Type type() const;
    const std::vector<Real> &fixedNominal() const;
    const std::vector<Real> &floatingNominal() const;

    const Schedule &fixedSchedule() const;
    const std::vector<Real> &fixedRate() const;
    const DayCounter &fixedDayCount() const;

    const Schedule &floatingSchedule() const;
    const ext::shared_ptr<IborIndex> &iborIndex() const;
    Spread spread() const;
    Real gearing() const;
    const std::vector<Spread>& spreads() const;
    const std::vector<Real>& gearings() const;
    const DayCounter &floatingDayCount() const;

    BusinessDayConvention paymentConvention() const;
    Integer paymentLag() const;
    const Calendar& paymentCalendar() const;

    const Leg &fixedLeg() const;
    const Leg &floatingLeg() const;
};

%shared_ptr(DiscountingSwapEngine)
class DiscountingSwapEngine : public PricingEngine {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") DiscountingSwapEngine;
    #endif
  public:
    DiscountingSwapEngine(const Handle<YieldTermStructure>& discountCurve,
                          std::optional<bool> includeSettlementDateFlows = std::nullopt,
                          const Date& settlementDate = Date(),
                          const Date& npvDate = Date());
    #if defined(SWIGJAVA)
    DiscountingSwapEngine(const Handle<YieldTermStructure>& discountCurve,
                          bool includeSettlementDateFlows,
                          const Date& settlementDate = Date(),
                          const Date& npvDate = Date());
    #endif
};


%{
using QuantLib::AssetSwap;
using QuantLib::OvernightIndexedSwapIndex;
%}

%shared_ptr(AssetSwap)
class AssetSwap : public Swap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") AssetSwap;
    #endif
  public:
    AssetSwap(bool payFixedRate,
              const ext::shared_ptr<Bond>& bond,
              Real bondCleanPrice,
              const ext::shared_ptr<IborIndex>& index,
              Spread spread,
              const Schedule& floatSchedule = Schedule(),
              const DayCounter& floatingDayCount = DayCounter(),
              bool parAssetSwap = true,
              Real gearing = 1.0,
              Real nonParRepayment = Null<Real>(),
              Date dealMaturity = Date());
    Real fairCleanPrice();
    Spread fairSpread();
};

%shared_ptr(FloatFloatSwap)
class FloatFloatSwap : public Swap {
  public:
    FloatFloatSwap(Type type, const std::vector<Real> &nominal1,
        const std::vector<Real> &nominal2, const Schedule &schedule1,
        const ext::shared_ptr<InterestRateIndex> &index1,
        const DayCounter &dayCount1, const Schedule &schedule2,
        const ext::shared_ptr<InterestRateIndex> &index2,
        const DayCounter &dayCount2,
        const bool intermediateCapitalExchange = false,
        const bool finalCapitalExchange = false,
        const std::vector<Real> &gearing1 = std::vector<Real>(),
        const std::vector<Real> &spread1 = std::vector<Real>(),
        const std::vector<Real> &cappedRate1 = std::vector<Real>(),
        const std::vector<Real> &flooredRate1 = std::vector<Real>(),
        const std::vector<Real> &gearing2 = std::vector<Real>(),
        const std::vector<Real> &spread2 = std::vector<Real>(),
        const std::vector<Real> &cappedRate2 = std::vector<Real>(),
        const std::vector<Real> &flooredRate2 = std::vector<Real>(),
        BusinessDayConvention paymentConvention1 = Following,
        BusinessDayConvention paymentConvention2 = Following);
    Spread fairSpread1();
    Spread fairSpread2();
};

%shared_ptr(OvernightIndexedSwap)
class OvernightIndexedSwap : public FixedVsFloatingSwap {
  public:
    OvernightIndexedSwap(
            Type type,
            Real nominal,
            const Schedule& schedule,
            Rate fixedRate,
            const DayCounter& fixedDC,
            const ext::shared_ptr<OvernightIndex>& index,
            Spread spread = 0.0,
            Integer paymentLag = 0,
            BusinessDayConvention paymentAdjustment = Following,
            Calendar paymentCalendar = Calendar(),
            bool telescopicValueDates = false,
            RateAveraging::Type averagingMethod = RateAveraging::Compound,
            Natural lookbackDays = Null<Natural>(),
            Natural lockoutDays = 0,
            bool applyObservationShift = false,
            std::optional<Integer> roundingPrecision = std::nullopt);
    
    OvernightIndexedSwap(
            Type type,
            std::vector<Real> nominals,
            const Schedule& schedule,
            Rate fixedRate,
            const DayCounter& fixedDC,
            const ext::shared_ptr<OvernightIndex>& index,
            Spread spread = 0.0,
            Integer paymentLag = 0,
            BusinessDayConvention paymentAdjustment = Following,
            Calendar paymentCalendar = Calendar(),
            bool telescopicValueDates = false,
            RateAveraging::Type averagingMethod = RateAveraging::Compound,
            Natural lookbackDays = Null<Natural>(),
            Natural lockoutDays = 0,
            bool applyObservationShift = false,
            std::optional<Integer> roundingPrecision = std::nullopt);

    OvernightIndexedSwap(Type type,
                         const std::vector<Real>& fixedNominals,
                         const Schedule& fixedSchedule,
                         Rate fixedRate,
                         const DayCounter& fixedDC,
                         const std::vector<Real>& overnightNominals,
                         const Schedule& overnightSchedule,
                         const ext::shared_ptr<OvernightIndex>& overnightIndex,
                         Spread spread = 0.0,
                         Integer paymentLag = 0,
                         BusinessDayConvention paymentAdjustment = Following,
                         const Calendar& paymentCalendar = Calendar(),
                         bool telescopicValueDates = false,
                         RateAveraging::Type averagingMethod = RateAveraging::Compound,
                         Natural lookbackDays = Null<Natural>(),
                         Natural lockoutDays = 0,
                         bool applyObservationShift = false,
                         std::optional<Integer> roundingPrecision = std::nullopt);

    Real overnightLegBPS();
    Real overnightLegNPV();
    // Inspectors
    Frequency paymentFrequency();
    ext::shared_ptr<OvernightIndex> overnightIndex() const;
    const Leg& overnightLeg();
    RateAveraging::Type averagingMethod();
    Natural lookbackDays() const;
    Natural lockoutDays() const;
    bool applyObservationShift() const;
    std::optional<Integer> roundingPrecision() const;
};

#if defined(SWIGPYTHON)
%rename (_MakeOIS) MakeOIS;
#endif
class MakeOIS {
        #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
        %feature("kwargs") MakeOIS;
        #endif
      public:
        MakeOIS(const Period& swapTenor,
                const ext::shared_ptr<OvernightIndex>& overnightIndex,
                doubleOrNull fixedRate = Null<Rate>(),
                const Period& fwdStart = 0*Days);

        %extend {
            ext::shared_ptr<OvernightIndexedSwap> makeOIS() {
                return (ext::shared_ptr<OvernightIndexedSwap>)(* $self);
            }
        }

        MakeOIS& receiveFixed(bool flag = true);
        MakeOIS& withType(Swap::Type type);
        MakeOIS& withNominal(Real n);
        MakeOIS& withSettlementDays(Natural settlementDays);
        MakeOIS& withEffectiveDate(const Date&);
        MakeOIS& withTerminationDate(const Date&);
        MakeOIS& withRule(DateGeneration::Rule r);
        MakeOIS& withFixedLegRule(DateGeneration::Rule r);
        MakeOIS& withOvernightLegRule(DateGeneration::Rule r);
        MakeOIS& withPaymentFrequency(Frequency f);
        MakeOIS& withFixedLegPaymentFrequency(Frequency f);
        MakeOIS& withOvernightLegPaymentFrequency(Frequency f);
        MakeOIS& withPaymentAdjustment(BusinessDayConvention convention);
        MakeOIS& withPaymentLag(Integer lag);
        MakeOIS& withPaymentCalendar(const Calendar& cal);
        MakeOIS& withCalendar(const Calendar& cal);
        MakeOIS& withFixedLegCalendar(const Calendar& cal);
        MakeOIS& withOvernightLegCalendar(const Calendar& cal);
        MakeOIS& withConvention(BusinessDayConvention bdc);
        MakeOIS& withFixedLegConvention(BusinessDayConvention bdc);
        MakeOIS& withOvernightLegConvention(BusinessDayConvention bdc);
        MakeOIS& withTerminationDateConvention(BusinessDayConvention bdc);
        MakeOIS& withFixedLegTerminationDateConvention(BusinessDayConvention bdc);
        MakeOIS& withOvernightLegTerminationDateConvention(BusinessDayConvention bdc);
        MakeOIS& withEndOfMonth(bool flag = true);
        MakeOIS& withMaturityEndOfMonth(bool flag = true);
        MakeOIS& withFixedLegEndOfMonth(bool flag = true);
        MakeOIS& withOvernightLegEndOfMonth(bool flag = true);
        MakeOIS& withFixedLegDayCount(const DayCounter& dc);
        MakeOIS& withOvernightLegSpread(Spread sp);
        MakeOIS& withDiscountingTermStructure(
                  const Handle<YieldTermStructure>& discountingTermStructure);
        MakeOIS& withTelescopicValueDates(bool telescopicValueDates);
        MakeOIS& withAveragingMethod(RateAveraging::Type averagingMethod);
        MakeOIS& withLookbackDays(Natural lookbackDays);
        MakeOIS& withLockoutDays(Natural lockoutDays);
        MakeOIS& withObservationShift(bool applyObservationShift = true);
        MakeOIS& withRoundingPrecision(std::optional<Integer> roundingPrecision);
        MakeOIS& withPricingEngine(
                              const ext::shared_ptr<PricingEngine>& engine);
};

#if defined(SWIGPYTHON)
%pythoncode {
_MAKEOIS_METHODS = {
    "receiveFixed": "receiveFixed",
    "swapType": "withType",
    "nominal": "withNominal",
    "settlementDays": "withSettlementDays",
    "effectiveDate": "withEffectiveDate",
    "terminationDate": "withTerminationDate",
    "dateGenerationRule": "withRule",
    "fixedLegRule": "withFixedLegRule",
    "overnightLegRule": "withOvernightLegRule",
    "paymentFrequency": "withPaymentFrequency",
    "fixedLegPaymentFrequency": "withFixedLegPaymentFrequency",
    "overnightLegPaymentFrequency": "withOvernightLegPaymentFrequency",
    "paymentAdjustmentConvention": "withPaymentAdjustment",
    "paymentLag": "withPaymentLag",
    "paymentCalendar": "withPaymentCalendar",
    "calendar": "withCalendar",
    "fixedLegCalendar": "withFixedLegCalendar",
    "overnightLegCalendar": "withOvernightLegCalendar",
    "convention": "withConvention",
    "fixedLegConvention": "withFixedLegConvention",
    "overnightLegConvention": "withOvernightLegConvention",
    "terminationDateConvention": "withTerminationDateConvention",
    "fixedLegTerminationDateConvention": "withFixedLegTerminationDateConvention",
    "overnightLegTerminationDateConvention": "withOvernightLegTerminationDateConvention",
    "endOfMonth": "withEndOfMonth",
    "maturityEndOfMonth": "withMaturityEndOfMonth", 
    "fixedLegEndOfMonth": "withFixedLegEndOfMonth",
    "overnightLegEndOfMonth": "withOvernightLegEndOfMonth",
    "fixedLegDayCount": "withFixedLegDayCount",
    "overnightLegSpread": "withOvernightLegSpread",
    "discountingTermStructure": "withDiscountingTermStructure",
    "telescopicValueDates": "withTelescopicValueDates",
    "averagingMethod": "withAveragingMethod",
    "lookbackDays": "withLookbackDays",
    "lockoutDays": "withLockoutDays",
    "applyObservationShift": "withObservationShift",
    "roundingPrecision": "withRoundingPrecision",
    "pricingEngine": "withPricingEngine",
}

def MakeOIS(swapTenor, overnightIndex, fixedRate=None, fwdStart=Period(0, Days), **kwargs):
    mv = _MakeOIS(swapTenor, overnightIndex, fixedRate, fwdStart)
    _apply_kwargs("MakeOIS", _MAKEOIS_METHODS, mv, kwargs)
    return mv.makeOIS()
}
#endif


%shared_ptr(MultipleResetsSwap)
class MultipleResetsSwap : public FixedVsFloatingSwap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") MultipleResetsSwap;
    #endif
  public:
    MultipleResetsSwap(Type type,
                       Real nominal,
                       Schedule fixedSchedule,
                       Rate fixedRate,
                       DayCounter fixedDayCount,
                       Schedule fullResetSchedule,
                       const ext::shared_ptr<IborIndex>& iborIndex,
                       Size resetsPerCoupon,
                       Spread spread = 0.0,
                       RateAveraging::Type averagingMethod = RateAveraging::Compound,
                       std::optional<BusinessDayConvention> paymentConvention = std::nullopt,
                       Integer paymentLag = 0,
                       const Calendar& paymentCalendar = Calendar());

    const Schedule& fullResetSchedule() const;
    Size resetsPerCoupon() const;
    RateAveraging::Type averagingMethod() const;
};


#if defined(SWIGPYTHON)
%rename (_MakeMultipleResetsSwap) MakeMultipleResetsSwap;
#endif
class MakeMultipleResetsSwap {
  public:
    MakeMultipleResetsSwap(const Period& tenor,
                           const ext::shared_ptr<IborIndex>& iborIndex,
                           Size resetsPerCoupon);

    %extend {
        ext::shared_ptr<MultipleResetsSwap> makeSwap() {
            return (ext::shared_ptr<MultipleResetsSwap>)(* $self);
        }
    }

    MakeMultipleResetsSwap& receiveFixed(bool flag = true);
    MakeMultipleResetsSwap& withType(Swap::Type type);
    MakeMultipleResetsSwap& withNominal(Real n);
    MakeMultipleResetsSwap& withFixedRate(Rate fixedRate);
    MakeMultipleResetsSwap& withSettlementDays(Natural settlementDays);
    MakeMultipleResetsSwap& withEffectiveDate(const Date&);
    MakeMultipleResetsSwap& withTerminationDate(const Date&);
    MakeMultipleResetsSwap& withForwardStart(const Period& fwdStart);
    MakeMultipleResetsSwap& withFixedLegFrequency(Frequency f);
    MakeMultipleResetsSwap& withFixedLegDayCount(const DayCounter& dc);
    MakeMultipleResetsSwap& withFixedLegConvention(BusinessDayConvention bdc);
    MakeMultipleResetsSwap& withFloatingLegSpread(Spread sp);
    MakeMultipleResetsSwap& withAveragingMethod(RateAveraging::Type m);
    MakeMultipleResetsSwap& withDiscountingTermStructure(const Handle<YieldTermStructure>&);
    MakeMultipleResetsSwap& withPricingEngine(const ext::shared_ptr<PricingEngine>&);
};

#if defined(SWIGPYTHON)
%pythoncode {
_MAKEMRS_METHODS = {
    "receiveFixed": "receiveFixed",
    "swapType": "withType",
    "nominal": "withNominal",
    "fixedRate": "withFixedRate",
    "settlementDays": "withSettlementDays",
    "effectiveDate": "withEffectiveDate",
    "terminationDate": "withTerminationDate",
    "forwardStart": "withForwardStart",
    "fixedLegFrequency": "withFixedLegFrequency",
    "fixedLegDayCount": "withFixedLegDayCount",
    "fixedLegConvention": "withFixedLegConvention",
    "floatingLegSpread": "withFloatingLegSpread",
    "averagingMethod": "withAveragingMethod",
    "discountingTermStructure": "withDiscountingTermStructure",
    "pricingEngine": "withPricingEngine",
}

def MakeMultipleResetsSwap(tenor, iborIndex, resetsPerCoupon, **kwargs):
    mv = _MakeMultipleResetsSwap(tenor, iborIndex, resetsPerCoupon)
    _apply_kwargs("MakeMultipleResetsSwap", _MAKEMRS_METHODS, mv, kwargs)
    return mv.makeSwap()
}
#endif


%shared_ptr(OvernightIndexedSwapIndex)
class OvernightIndexedSwapIndex : public SwapIndex {
  public:
    OvernightIndexedSwapIndex(
              const std::string& familyName,
              const Period& tenor,
              Natural settlementDays,
              Currency currency,
              const ext::shared_ptr<OvernightIndex>& overnightIndex,
              bool telescopicValueDates = false,
              RateAveraging::Type averagingMethod = RateAveraging::Compound);
    //! \name Inspectors
    //@{
    ext::shared_ptr<OvernightIndex> overnightIndex() const;
    /*! \warning Relinking the term structure underlying the index will
                 not have effect on the returned swap.
    */
    ext::shared_ptr<OvernightIndexedSwap> underlyingSwap(
                                            const Date& fixingDate) const;
};

%inline %{
    ext::shared_ptr<OvernightIndexedSwap> as_overnight_swap_index(
                          const ext::shared_ptr<InterestRateIndex>& index) {
        return ext::dynamic_pointer_cast<OvernightIndexedSwap>(index);
    }
%}

%shared_ptr(ZeroCouponSwap)
class ZeroCouponSwap : public Swap {
  public:
    ZeroCouponSwap(Type type,
                   Real baseNominal,
                   const Date& startDate,
                   const Date& maturityDate, 
                   Real fixedPayment,
                   ext::shared_ptr<IborIndex> iborIndex,
                   const Calendar& paymentCalendar,
                   BusinessDayConvention paymentConvention = Following,
                   Natural paymentDelay = 0);

    ZeroCouponSwap(Type type,
                   Real baseNominal,
                   const Date& startDate,
                   const Date& maturityDate,
                   Rate fixedRate,
                   const DayCounter& fixedDayCounter,
                   ext::shared_ptr<IborIndex> iborIndex,
                   const Calendar& paymentCalendar,
                   BusinessDayConvention paymentConvention = Following,
                   Natural paymentDelay = 0);

    // Inspectors
    Type type() const;
    Real baseNominal() const;
    const ext::shared_ptr<IborIndex>& iborIndex() const;
    
    const Leg& fixedLeg() const;
    const Leg& floatingLeg() const;
    Real fixedPayment() const;

    Real fixedLegNPV() const;
    Real floatingLegNPV() const;
    Real fairFixedPayment() const;
    Rate fairFixedRate(const DayCounter& dayCounter) const;
};

%shared_ptr(BMASwap)
class BMASwap : public Swap {
  public:
    BMASwap(Type type,
            Real nominal,
            Schedule liborSchedule,
            Rate liborFraction,
            Rate liborSpread,
            const ext::shared_ptr<IborIndex>& liborIndex,
            const DayCounter& liborDayCount,
            Schedule bmaSchedule,
            const ext::shared_ptr<BMAIndex>& bmaIndex,
            const DayCounter& bmaDayCount);

    Real liborFraction() const;
    Spread liborSpread() const;
    Real nominal() const;
    Type type() const;
    const Leg& bmaLeg() const;
    const Leg& liborLeg() const;

    Real liborLegBPS() const;
    Real liborLegNPV() const;
    Rate fairLiborFraction() const;
    Spread fairLiborSpread() const;

    Real bmaLegBPS() const;
    Real bmaLegNPV() const;
};


%shared_ptr(EquityTotalReturnSwap)
class EquityTotalReturnSwap : public Swap {
  public:
    EquityTotalReturnSwap(Type type,
                          Real nominal,
                          Schedule schedule,
                          ext::shared_ptr<EquityIndex> equityIndex,
                          const ext::shared_ptr<IborIndex>& interestRateIndex,
                          DayCounter dayCounter,
                          Rate margin,
                          Real gearing = 1.0,
                          Calendar paymentCalendar = Calendar(),
                          BusinessDayConvention paymentConvention = Unadjusted,
                          Natural paymentDelay = 0);

    EquityTotalReturnSwap(Type type,
                          Real nominal,
                          Schedule schedule,
                          ext::shared_ptr<EquityIndex> equityIndex,
                          const ext::shared_ptr<OvernightIndex>& interestRateIndex,
                          DayCounter dayCounter,
                          Rate margin,
                          Real gearing = 1.0,
                          Calendar paymentCalendar = Calendar(),
                          BusinessDayConvention paymentConvention = Unadjusted,
                          Natural paymentDelay = 0);

    // Inspectors
    Type type() const;
    Real nominal() const;
    
    const ext::shared_ptr<EquityIndex>& equityIndex() const;
    const ext::shared_ptr<InterestRateIndex>& interestRateIndex() const;
    
    const Schedule& schedule() const;
    const DayCounter& dayCounter() const;
    Rate margin() const;
    Real gearing() const;
    const Calendar& paymentCalendar() const;
    BusinessDayConvention paymentConvention() const;
    Natural paymentDelay() const;

    const Leg& equityLeg() const;
    const Leg& interestRateLeg() const;

    Real equityLegNPV() const;
    Real interestRateLegNPV() const;
    Real fairMargin() const;
};


%{
using QuantLib::ConstNotionalCrossCurrencySwap;
using QuantLib::ConstNotionalCrossCurrencyFixedVsFloatingSwap;
using QuantLib::ConstNotionalCrossCurrencyBasisSwap;
using QuantLib::MtMCrossCurrencyBasisSwap;
using QuantLib::DiscountingConstNotionalCrossCurrencySwapEngine;
using QuantLib::DiscountingMtMCrossCurrencyBasisSwapEngine;
using QuantLib::MakeConstNotionalCrossCurrencyFixedVsFloatingSwap;
using QuantLib::MakeConstNotionalCrossCurrencyBasisSwap;
using QuantLib::MakeMtMCrossCurrencyBasisSwap;
%}

%shared_ptr(ConstNotionalCrossCurrencySwap)
class ConstNotionalCrossCurrencySwap : public Swap {
  public:
    ConstNotionalCrossCurrencySwap(const Leg& firstLeg, const Currency& firstLegCcy,
                                   const Leg& secondLeg, const Currency& secondLegCcy);
    ConstNotionalCrossCurrencySwap(const std::vector<Leg>& legs,
                                   const std::vector<bool>& payer,
                                   const std::vector<Currency>& currencies);
    const Currency& legCurrency(Size j) const;
    Real inCcyLegNPV(Size j) const;
    Real inCcyLegBPS(Size j) const;
};

%shared_ptr(ConstNotionalCrossCurrencyFixedVsFloatingSwap)
class ConstNotionalCrossCurrencyFixedVsFloatingSwap : public ConstNotionalCrossCurrencySwap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") ConstNotionalCrossCurrencyFixedVsFloatingSwap;
    #endif
  public:
    ConstNotionalCrossCurrencyFixedVsFloatingSwap(
        Type type, Real fixedNominal, const Currency& fixedCurrency,
        const Schedule& fixedSchedule, Rate fixedRate,
        const DayCounter& fixedDayCount, BusinessDayConvention fixedPaymentBdc,
        Natural fixedPaymentLag, const Calendar& fixedPaymentCalendar,
        Real floatNominal, const Currency& floatCurrency,
        const Schedule& floatSchedule,
        const ext::shared_ptr<IborIndex>& floatIndex, Spread floatSpread,
        BusinessDayConvention floatPaymentBdc, Natural floatPaymentLag,
        const Calendar& floatPaymentCalendar,
        const bool telescopicValueDates = false,
        bool floatCompoundSpread = false,
        Natural floatLookbackDays = Null<Natural>(),
        bool floatObservationShift = false,
        Natural floatLockoutDays = 0,
        RateAveraging::Type floatAveragingMethod = RateAveraging::Compound,
        std::optional<bool> useIndexedCoupons = std::nullopt,
        StubIndexSelection floatStubIndexSelection = StubIndexSelection());

    Type type() const;

    Real fixedNominal() const;
    const Currency& fixedCurrency() const;
    const Schedule& fixedSchedule() const;
    Rate fixedRate() const;
    const DayCounter& fixedDayCount() const;
    BusinessDayConvention fixedPaymentBdc() const;
    Natural fixedPaymentLag() const;
    const Calendar& fixedPaymentCalendar() const;

    Real floatNominal() const;
    const Currency& floatCurrency() const;
    const Schedule& floatSchedule() const;
    const ext::shared_ptr<IborIndex>& floatIndex() const;
    Rate floatSpread() const;
    BusinessDayConvention floatPaymentBdc() const;
    Natural floatPaymentLag() const;
    const Calendar& floatPaymentCalendar() const;
    bool floatCompoundSpread() const;
    Natural floatLookbackDays() const;
    Natural floatLockoutDays() const;
    RateAveraging::Type floatAveragingMethod() const;

    Rate fairRate() const;
    Spread fairSpread() const;
};

%shared_ptr(ConstNotionalCrossCurrencyBasisSwap)
class ConstNotionalCrossCurrencyBasisSwap : public ConstNotionalCrossCurrencySwap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") ConstNotionalCrossCurrencyBasisSwap;
    #endif
  public:
    ConstNotionalCrossCurrencyBasisSwap(
        Real payNominal, const Currency& payCurrency, const Schedule& paySchedule,
        const ext::shared_ptr<IborIndex>& payIndex, Spread paySpread, Real payGearing, Real recNominal,
        const Currency& recCurrency, const Schedule& recSchedule, const ext::shared_ptr<IborIndex>& recIndex,
        Spread recSpread, Real recGearing, Integer payPaymentLag = 0, Integer recPaymentLag = 0,
        bool payCompoundSpread = false, Natural payLookbackDays = Null<Natural>(), bool payObservationShift = false,
        Natural payLockoutDays = 0, RateAveraging::Type payAveragingMethod = RateAveraging::Compound,
        bool recCompoundSpread = false, Natural recLookbackDays = Null<Natural>(), bool recObservationShift = false,
        Natural recLockoutDays = 0, RateAveraging::Type recAveragingMethod = RateAveraging::Compound,
        const bool telescopicValueDates = false,
        std::optional<bool> useIndexedCoupons = std::nullopt,
        bool paymentLagOnNotionalExchanges = false,
        StubIndexSelection payStubIndexSelection = StubIndexSelection(),
        StubIndexSelection recStubIndexSelection = StubIndexSelection());

    Real payNominal() const;
    const Currency& payCurrency() const;
    const Schedule& paySchedule() const;
    const ext::shared_ptr<IborIndex>& payIndex() const;
    Spread paySpread() const;
    Real payGearing() const;

    Real recNominal() const;
    const Currency& recCurrency() const;
    const Schedule& recSchedule() const;
    const ext::shared_ptr<IborIndex>& recIndex() const;
    Spread recSpread() const;
    Real recGearing() const;
    const StubIndexSelection& payStubIndexSelection() const;
    const StubIndexSelection& recStubIndexSelection() const;

    Spread fairPaySpread() const;
    Spread fairRecSpread() const;
};

%shared_ptr(MtMCrossCurrencyBasisSwap)
class MtMCrossCurrencyBasisSwap : public Swap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") MtMCrossCurrencyBasisSwap;
    #endif
  public:
    enum Type { PayFxBaseCurrency, ReceiveFxBaseCurrency };

    MtMCrossCurrencyBasisSwap(
        Type type,
        Real fxBaseNominal, Currency fxBaseCurrency, Schedule fxBaseSchedule,
        const ext::shared_ptr<IborIndex>& fxBaseIndex, Spread fxBaseSpread, Real fxBaseGearing,
        Real fxQuoteNominal, Currency fxQuoteCurrency, Schedule fxQuoteSchedule,
        const ext::shared_ptr<IborIndex>& fxQuoteIndex, Spread fxQuoteSpread, Real fxQuoteGearing,
        bool isFxBaseCurrencyLegResettable,
        Natural fxResetFixingDays = 0,
        Calendar fxResetFixingCalendar = Calendar(),
        Integer fxBasePaymentLag = 0, Integer fxQuotePaymentLag = 0,
        BusinessDayConvention fxBasePaymentConvention = Following,
        BusinessDayConvention fxQuotePaymentConvention = Following,
        bool fxBaseCompoundSpread = false, Natural fxBaseLookbackDays = Null<Natural>(),
        bool fxBaseObservationShift = false, Natural fxBaseLockoutDays = 0,
        RateAveraging::Type fxBaseAveragingMethod = RateAveraging::Compound,
        bool fxQuoteCompoundSpread = false, Natural fxQuoteLookbackDays = Null<Natural>(),
        bool fxQuoteObservationShift = false, Natural fxQuoteLockoutDays = 0,
        RateAveraging::Type fxQuoteAveragingMethod = RateAveraging::Compound,
        bool telescopicValueDates = false,
        std::optional<bool> useIndexedCoupons = std::nullopt,
        StubIndexSelection fxBaseStubIndexSelection = StubIndexSelection(),
        StubIndexSelection fxQuoteStubIndexSelection = StubIndexSelection());

    Type type() const;
    bool paysFxBaseCurrency() const;

    Real fxBaseNominal() const;
    const Currency& fxBaseCurrency() const;
    const Schedule& fxBaseSchedule() const;
    const ext::shared_ptr<IborIndex>& fxBaseIndex() const;
    Spread fxBaseSpread() const;
    Real fxBaseGearing() const;
    const StubIndexSelection& fxBaseStubIndexSelection() const;
    const StubIndexSelection& fxQuoteStubIndexSelection() const;

    Real fxQuoteNominal() const;
    const Currency& fxQuoteCurrency() const;
    const Schedule& fxQuoteSchedule() const;
    const ext::shared_ptr<IborIndex>& fxQuoteIndex() const;
    Spread fxQuoteSpread() const;
    Real fxQuoteGearing() const;

    Real payNominal() const;
    const Currency& payCurrency() const;
    const Schedule& paySchedule() const;
    const ext::shared_ptr<IborIndex>& payIndex() const;
    Spread paySpread() const;
    Real payGearing() const;

    Real recNominal() const;
    const Currency& recCurrency() const;
    const Schedule& recSchedule() const;
    const ext::shared_ptr<IborIndex>& recIndex() const;
    Spread recSpread() const;
    Real recGearing() const;

    bool isFxBaseCurrencyLegResettable() const;
    Size resettingLegIndex() const;
    Size constantLegIndex() const;
    const Leg& resettingLeg() const;
    const Leg& constantLeg() const;
    const Currency& legCurrency(Size j) const;
    Real inCcyLegNPV(Size j) const;
    Real constantLegNotional() const;
    Natural fxResetFixingDays() const;
    Calendar fxResetFixingCalendar() const;
    BusinessDayConvention fxBasePaymentConvention() const;
    BusinessDayConvention fxQuotePaymentConvention() const;
    const std::vector<Real>& fxResetRates() const;
    const std::vector<Real>& fxResetNotionals() const;

    Spread fairFxBaseSpread() const;
    Spread fairFxQuoteSpread() const;
    Spread fairPaySpread() const;
    Spread fairRecSpread() const;
};

%shared_ptr(DiscountingConstNotionalCrossCurrencySwapEngine)
class DiscountingConstNotionalCrossCurrencySwapEngine : public PricingEngine {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") DiscountingConstNotionalCrossCurrencySwapEngine;
    #endif
  public:
    DiscountingConstNotionalCrossCurrencySwapEngine(
        const Currency& domesticCcy, const Handle<YieldTermStructure>& domesticCcyDiscountCurve,
        const Currency& foreignCcy, const Handle<YieldTermStructure>& foreignCcyDiscountCurve,
        const Handle<Quote>& spotFX, std::optional<bool> includeSettlementDateFlows = std::nullopt,
        const Date& settlementDate = Date(), const Date& npvDate = Date(), const Date& spotFXSettleDate = Date());
};

%shared_ptr(DiscountingMtMCrossCurrencyBasisSwapEngine)
class DiscountingMtMCrossCurrencyBasisSwapEngine : public PricingEngine {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") DiscountingMtMCrossCurrencyBasisSwapEngine;
    #endif
  public:
    DiscountingMtMCrossCurrencyBasisSwapEngine(
        const Currency& domesticCcy, const Handle<YieldTermStructure>& domesticCcyDiscountCurve,
        const Currency& foreignCcy, const Handle<YieldTermStructure>& foreignCcyDiscountCurve,
        const Handle<Quote>& spotFX, std::optional<bool> includeSettlementDateFlows = std::nullopt,
        const Date& settlementDate = Date(), const Date& npvDate = Date(),
        const Date& spotFXSettleDate = Date());
};

#if defined(SWIGPYTHON)
%rename (_MakeConstNotionalCrossCurrencyFixedVsFloatingSwap) MakeConstNotionalCrossCurrencyFixedVsFloatingSwap;
#endif
class MakeConstNotionalCrossCurrencyFixedVsFloatingSwap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") MakeConstNotionalCrossCurrencyFixedVsFloatingSwap;
    #endif
  public:
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap(
            const Period& swapTenor,
            Currency fixedCurrency,
            ext::shared_ptr<IborIndex> floatIndex);

    %extend {
        ext::shared_ptr<ConstNotionalCrossCurrencyFixedVsFloatingSwap> makeSwap() {
            return (ext::shared_ptr<ConstNotionalCrossCurrencyFixedVsFloatingSwap>)(* $self);
        }
    }

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& payFixed(bool flag = true);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& receiveFixed(bool flag = true);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withType(Swap::Type type);

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedRate(Rate fixedRate);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedNominal(Real n);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatNominal(Real n);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFxSpot(const Handle<Quote>& spotFX);

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatCurrency(const Currency& ccy);

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withSettlementDays(Natural settlementDays);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withForwardStart(const Period& forwardStart);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withEffectiveDate(const Date& effectiveDate);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withTerminationDate(const Date& terminationDate);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withCalendar(const Calendar& cal);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withRule(DateGeneration::Rule r);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withEndOfMonth(bool flag = true);

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedFrequency(Frequency f);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedDayCount(const DayCounter& dc);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedPaymentConvention(BusinessDayConvention bdc);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedPaymentLag(Natural lag);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedPaymentCalendar(const Calendar& cal);

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatFrequency(Frequency f);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatSpread(Spread sp);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatPaymentConvention(BusinessDayConvention bdc);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatPaymentLag(Natural lag);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatPaymentCalendar(const Calendar& cal);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withIndexedCoupons(bool flag = true);

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatCompoundSpread(bool flag = true);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatLookbackDays(Natural lookbackDays);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatLockoutDays(Natural lockoutDays);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatObservationShift(bool flag = true);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatAveragingMethod(RateAveraging::Type averagingMethod);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withTelescopicValueDates(bool flag = true);

    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFixedDiscountCurve(const Handle<YieldTermStructure>& fixedDiscountCurve);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withFloatDiscountCurve(const Handle<YieldTermStructure>& floatDiscountCurve);
    MakeConstNotionalCrossCurrencyFixedVsFloatingSwap& withPricingEngine(const ext::shared_ptr<PricingEngine>& engine);
};

#if defined(SWIGPYTHON)
%pythoncode {
_MAKE_CNXCCYFF_METHODS = {
    "payFixed": "payFixed",
    "receiveFixed": "receiveFixed",
    "swapType": "withType",
    "fixedRate": "withFixedRate",
    "fixedNominal": "withFixedNominal",
    "floatNominal": "withFloatNominal",
    "fxSpot": "withFxSpot",
    "floatCurrency": "withFloatCurrency",
    "settlementDays": "withSettlementDays",
    "forwardStart": "withForwardStart",
    "effectiveDate": "withEffectiveDate",
    "terminationDate": "withTerminationDate",
    "calendar": "withCalendar",
    "rule": "withRule",
    "endOfMonth": "withEndOfMonth",
    "fixedFrequency": "withFixedFrequency",
    "fixedDayCount": "withFixedDayCount",
    "fixedPaymentConvention": "withFixedPaymentConvention",
    "fixedPaymentLag": "withFixedPaymentLag",
    "fixedPaymentCalendar": "withFixedPaymentCalendar",
    "floatFrequency": "withFloatFrequency",
    "floatSpread": "withFloatSpread",
    "floatPaymentConvention": "withFloatPaymentConvention",
    "floatPaymentLag": "withFloatPaymentLag",
    "floatPaymentCalendar": "withFloatPaymentCalendar",
    "indexedCoupons": "withIndexedCoupons",
    "floatCompoundSpread": "withFloatCompoundSpread",
    "floatLookbackDays": "withFloatLookbackDays",
    "floatLockoutDays": "withFloatLockoutDays",
    "floatObservationShift": "withFloatObservationShift",
    "floatAveragingMethod": "withFloatAveragingMethod",
    "telescopicValueDates": "withTelescopicValueDates",
    "fixedDiscountCurve": "withFixedDiscountCurve",
    "floatDiscountCurve": "withFloatDiscountCurve",
    "pricingEngine": "withPricingEngine",
}

def MakeConstNotionalCrossCurrencyFixedVsFloatingSwap(swapTenor, fixedCurrency, floatIndex, **kwargs):
    mk = _MakeConstNotionalCrossCurrencyFixedVsFloatingSwap(swapTenor, fixedCurrency, floatIndex)
    _apply_kwargs("MakeConstNotionalCrossCurrencyFixedVsFloatingSwap", _MAKE_CNXCCYFF_METHODS, mk, kwargs)
    return mk.makeSwap()

}
#endif


#if defined(SWIGPYTHON)
%rename (_MakeConstNotionalCrossCurrencyBasisSwap) MakeConstNotionalCrossCurrencyBasisSwap;
#endif
class MakeConstNotionalCrossCurrencyBasisSwap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") MakeConstNotionalCrossCurrencyBasisSwap;
    #endif
  public:
    MakeConstNotionalCrossCurrencyBasisSwap(const Period& swapTenor,
                                            ext::shared_ptr<IborIndex> payIndex,
                                            ext::shared_ptr<IborIndex> recIndex);

    %extend {
        ext::shared_ptr<ConstNotionalCrossCurrencyBasisSwap> makeSwap() {
            return (ext::shared_ptr<ConstNotionalCrossCurrencyBasisSwap>)(* $self);
        }
    }

    MakeConstNotionalCrossCurrencyBasisSwap& withPayNominal(Real n);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecNominal(Real n);
    MakeConstNotionalCrossCurrencyBasisSwap& withFxSpot(const Handle<Quote>& spotFX);

    MakeConstNotionalCrossCurrencyBasisSwap& withPayCurrency(const Currency& ccy);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecCurrency(const Currency& ccy);

    MakeConstNotionalCrossCurrencyBasisSwap& withSettlementDays(Natural settlementDays);
    MakeConstNotionalCrossCurrencyBasisSwap& withEffectiveDate(const Date& effectiveDate);
    MakeConstNotionalCrossCurrencyBasisSwap& withForwardStart(const Period& forwardStart);
    MakeConstNotionalCrossCurrencyBasisSwap& withTerminationDate(const Date& terminationDate);
    MakeConstNotionalCrossCurrencyBasisSwap& withCalendar(const Calendar& cal);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayCalendar(const Calendar& cal);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecCalendar(const Calendar& cal);
    MakeConstNotionalCrossCurrencyBasisSwap& withPaymentConvention(BusinessDayConvention bdc);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayPaymentConvention(BusinessDayConvention bdc);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecPaymentConvention(BusinessDayConvention bdc);
    MakeConstNotionalCrossCurrencyBasisSwap& withRule(DateGeneration::Rule r);
    MakeConstNotionalCrossCurrencyBasisSwap& withEndOfMonth(bool flag = true);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayFrequency(Frequency f);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecFrequency(Frequency f);

    MakeConstNotionalCrossCurrencyBasisSwap& withPaySpread(Spread sp);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecSpread(Spread sp);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayGearing(Real g);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecGearing(Real g);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayPaymentLag(Integer lag);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecPaymentLag(Integer lag);
    MakeConstNotionalCrossCurrencyBasisSwap& withIndexedCoupons(bool flag = true);

    MakeConstNotionalCrossCurrencyBasisSwap& withPayCompoundSpread(bool flag = true);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecCompoundSpread(bool flag = true);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayLookbackDays(Natural lookbackDays);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecLookbackDays(Natural lookbackDays);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayLockoutDays(Natural lockoutDays);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecLockoutDays(Natural lockoutDays);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayObservationShift(bool flag = true);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecObservationShift(bool flag = true);
    MakeConstNotionalCrossCurrencyBasisSwap& withPayAveragingMethod(RateAveraging::Type averagingMethod);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecAveragingMethod(RateAveraging::Type averagingMethod);
    MakeConstNotionalCrossCurrencyBasisSwap& withTelescopicValueDates(bool flag = true);

    MakeConstNotionalCrossCurrencyBasisSwap& withPayDiscountCurve(const Handle<YieldTermStructure>& payDiscountCurve);
    MakeConstNotionalCrossCurrencyBasisSwap& withRecDiscountCurve(const Handle<YieldTermStructure>& recDiscountCurve);
    MakeConstNotionalCrossCurrencyBasisSwap& withPricingEngine(const ext::shared_ptr<PricingEngine>& engine);
};

#if defined(SWIGPYTHON)
%pythoncode {
_MAKE_CNXCCYBS_METHODS = {
    "payNominal": "withPayNominal",
    "recNominal": "withRecNominal",
    "fxSpot": "withFxSpot",
    "payCurrency": "withPayCurrency",
    "recCurrency": "withRecCurrency",
    "settlementDays": "withSettlementDays",
    "effectiveDate": "withEffectiveDate",
    "forwardStart": "withForwardStart",
    "terminationDate": "withTerminationDate",
    "calendar": "withCalendar",
    "payCalendar": "withPayCalendar",
    "recCalendar": "withRecCalendar",
    "paymentConvention": "withPaymentConvention",
    "payPaymentConvention": "withPayPaymentConvention",
    "recPaymentConvention": "withRecPaymentConvention",
    "rule": "withRule",
    "endOfMonth": "withEndOfMonth",
    "payFrequency": "withPayFrequency",
    "recFrequency": "withRecFrequency",
    "paySpread": "withPaySpread",
    "recSpread": "withRecSpread",
    "payGearing": "withPayGearing",
    "recGearing": "withRecGearing",
    "payPaymentLag": "withPayPaymentLag",
    "recPaymentLag": "withRecPaymentLag",
    "indexedCoupons": "withIndexedCoupons",
    "payCompoundSpread": "withPayCompoundSpread",
    "recCompoundSpread": "withRecCompoundSpread",
    "payLookbackDays": "withPayLookbackDays",
    "recLookbackDays": "withRecLookbackDays",
    "payLockoutDays": "withPayLockoutDays",
    "recLockoutDays": "withRecLockoutDays",
    "payObservationShift": "withPayObservationShift",
    "recObservationShift": "withRecObservationShift",
    "payAveragingMethod": "withPayAveragingMethod",
    "recAveragingMethod": "withRecAveragingMethod",
    "telescopicValueDates": "withTelescopicValueDates",
    "payDiscountCurve": "withPayDiscountCurve",
    "recDiscountCurve": "withRecDiscountCurve",
    "pricingEngine": "withPricingEngine",
}

def MakeConstNotionalCrossCurrencyBasisSwap(swapTenor, payIndex, recIndex, **kwargs):
    mk = _MakeConstNotionalCrossCurrencyBasisSwap(swapTenor, payIndex, recIndex)
    _apply_kwargs("MakeConstNotionalCrossCurrencyBasisSwap", _MAKE_CNXCCYBS_METHODS, mk, kwargs)
    return mk.makeSwap()

}
#endif


#if defined(SWIGPYTHON)
%rename (_MakeMtMCrossCurrencyBasisSwap) MakeMtMCrossCurrencyBasisSwap;
#endif
class MakeMtMCrossCurrencyBasisSwap {
    #if !defined(SWIGJAVA) && !defined(SWIGCSHARP)
    %feature("kwargs") MakeMtMCrossCurrencyBasisSwap;
    #endif
  public:
    MakeMtMCrossCurrencyBasisSwap(const Period& swapTenor,
                                  ext::shared_ptr<IborIndex> fxBaseIndex,
                                  ext::shared_ptr<IborIndex> fxQuoteIndex);

    %extend {
        ext::shared_ptr<MtMCrossCurrencyBasisSwap> makeSwap() {
            return (ext::shared_ptr<MtMCrossCurrencyBasisSwap>)(* $self);
        }
    }

    MakeMtMCrossCurrencyBasisSwap& payFxBaseCurrency(bool flag = true);
    MakeMtMCrossCurrencyBasisSwap& receiveFxBaseCurrency(bool flag = true);
    MakeMtMCrossCurrencyBasisSwap& withType(MtMCrossCurrencyBasisSwap::Type type);

    MakeMtMCrossCurrencyBasisSwap& withFxBaseCurrencyLegResettable(bool flag = true);

    MakeMtMCrossCurrencyBasisSwap& withFxBaseNominal(Real n);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteNominal(Real n);
    MakeMtMCrossCurrencyBasisSwap& withFxSpot(const Handle<Quote>& spotFX);

    MakeMtMCrossCurrencyBasisSwap& withFxBaseCurrency(const Currency& ccy);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteCurrency(const Currency& ccy);

    MakeMtMCrossCurrencyBasisSwap& withSettlementDays(Natural settlementDays);
    MakeMtMCrossCurrencyBasisSwap& withEffectiveDate(const Date& effectiveDate);
    MakeMtMCrossCurrencyBasisSwap& withForwardStart(const Period& forwardStart);
    MakeMtMCrossCurrencyBasisSwap& withTerminationDate(const Date& terminationDate);
    MakeMtMCrossCurrencyBasisSwap& withCalendar(const Calendar& cal);
    MakeMtMCrossCurrencyBasisSwap& withFxBaseCalendar(const Calendar& cal);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteCalendar(const Calendar& cal);
    MakeMtMCrossCurrencyBasisSwap& withPaymentConvention(BusinessDayConvention bdc);
    MakeMtMCrossCurrencyBasisSwap& withFxBasePaymentConvention(BusinessDayConvention bdc);
    MakeMtMCrossCurrencyBasisSwap& withFxQuotePaymentConvention(BusinessDayConvention bdc);
    MakeMtMCrossCurrencyBasisSwap& withRule(DateGeneration::Rule r);
    MakeMtMCrossCurrencyBasisSwap& withEndOfMonth(bool flag = true);
    MakeMtMCrossCurrencyBasisSwap& withFxBaseFrequency(Frequency f);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteFrequency(Frequency f);

    MakeMtMCrossCurrencyBasisSwap& withFxBaseSpread(Spread sp);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteSpread(Spread sp);
    MakeMtMCrossCurrencyBasisSwap& withFxBaseGearing(Real g);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteGearing(Real g);
    MakeMtMCrossCurrencyBasisSwap& withFxBasePaymentLag(Integer lag);
    MakeMtMCrossCurrencyBasisSwap& withFxQuotePaymentLag(Integer lag);
    MakeMtMCrossCurrencyBasisSwap& withIndexedCoupons(bool flag = true);

    MakeMtMCrossCurrencyBasisSwap& withFxResetFixingDays(Natural fixingDays);
    MakeMtMCrossCurrencyBasisSwap& withFxResetFixingCalendar(const Calendar& cal);

    MakeMtMCrossCurrencyBasisSwap& withFxBaseCompoundSpread(bool flag = true);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteCompoundSpread(bool flag = true);
    MakeMtMCrossCurrencyBasisSwap& withFxBaseLookbackDays(Natural lookbackDays);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteLookbackDays(Natural lookbackDays);
    MakeMtMCrossCurrencyBasisSwap& withFxBaseLockoutDays(Natural lockoutDays);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteLockoutDays(Natural lockoutDays);
    MakeMtMCrossCurrencyBasisSwap& withFxBaseObservationShift(bool flag = true);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteObservationShift(bool flag = true);
    MakeMtMCrossCurrencyBasisSwap& withFxBaseAveragingMethod(RateAveraging::Type averagingMethod);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteAveragingMethod(RateAveraging::Type averagingMethod);
    MakeMtMCrossCurrencyBasisSwap& withTelescopicValueDates(bool flag = true);

    MakeMtMCrossCurrencyBasisSwap& withFxBaseDiscountCurve(const Handle<YieldTermStructure>& fxBaseDiscountCurve);
    MakeMtMCrossCurrencyBasisSwap& withFxQuoteDiscountCurve(const Handle<YieldTermStructure>& fxQuoteDiscountCurve);
    MakeMtMCrossCurrencyBasisSwap& withPricingEngine(const ext::shared_ptr<PricingEngine>& engine);
};

#if defined(SWIGPYTHON)
%pythoncode {
_MAKE_MTMXCCYBS_METHODS = {
    "payFxBaseCurrency": "payFxBaseCurrency",
    "receiveFxBaseCurrency": "receiveFxBaseCurrency",
    "swapType": "withType",
    "fxBaseCurrencyLegResettable": "withFxBaseCurrencyLegResettable",
    "fxBaseNominal": "withFxBaseNominal",
    "fxQuoteNominal": "withFxQuoteNominal",
    "fxSpot": "withFxSpot",
    "fxBaseCurrency": "withFxBaseCurrency",
    "fxQuoteCurrency": "withFxQuoteCurrency",
    "settlementDays": "withSettlementDays",
    "effectiveDate": "withEffectiveDate",
    "forwardStart": "withForwardStart",
    "terminationDate": "withTerminationDate",
    "calendar": "withCalendar",
    "fxBaseCalendar": "withFxBaseCalendar",
    "fxQuoteCalendar": "withFxQuoteCalendar",
    "paymentConvention": "withPaymentConvention",
    "fxBasePaymentConvention": "withFxBasePaymentConvention",
    "fxQuotePaymentConvention": "withFxQuotePaymentConvention",
    "rule": "withRule",
    "endOfMonth": "withEndOfMonth",
    "fxBaseFrequency": "withFxBaseFrequency",
    "fxQuoteFrequency": "withFxQuoteFrequency",
    "fxBaseSpread": "withFxBaseSpread",
    "fxQuoteSpread": "withFxQuoteSpread",
    "fxBaseGearing": "withFxBaseGearing",
    "fxQuoteGearing": "withFxQuoteGearing",
    "fxBasePaymentLag": "withFxBasePaymentLag",
    "fxQuotePaymentLag": "withFxQuotePaymentLag",
    "indexedCoupons": "withIndexedCoupons",
    "fxResetFixingDays": "withFxResetFixingDays",
    "fxResetFixingCalendar": "withFxResetFixingCalendar",
    "fxBaseCompoundSpread": "withFxBaseCompoundSpread",
    "fxQuoteCompoundSpread": "withFxQuoteCompoundSpread",
    "fxBaseLookbackDays": "withFxBaseLookbackDays",
    "fxQuoteLookbackDays": "withFxQuoteLookbackDays",
    "fxBaseLockoutDays": "withFxBaseLockoutDays",
    "fxQuoteLockoutDays": "withFxQuoteLockoutDays",
    "fxBaseObservationShift": "withFxBaseObservationShift",
    "fxQuoteObservationShift": "withFxQuoteObservationShift",
    "fxBaseAveragingMethod": "withFxBaseAveragingMethod",
    "fxQuoteAveragingMethod": "withFxQuoteAveragingMethod",
    "telescopicValueDates": "withTelescopicValueDates",
    "fxBaseDiscountCurve": "withFxBaseDiscountCurve",
    "fxQuoteDiscountCurve": "withFxQuoteDiscountCurve",
    "pricingEngine": "withPricingEngine",
}

def MakeMtMCrossCurrencyBasisSwap(swapTenor, fxBaseIndex, fxQuoteIndex, **kwargs):
    mk = _MakeMtMCrossCurrencyBasisSwap(swapTenor, fxBaseIndex, fxQuoteIndex)
    _apply_kwargs("MakeMtMCrossCurrencyBasisSwap", _MAKE_MTMXCCYBS_METHODS, mk, kwargs)
    return mk.makeSwap()

}
#endif


#endif
