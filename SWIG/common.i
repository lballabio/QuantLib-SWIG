
/*
 Copyright (C) 2000, 2001, 2002, 2003 RiskMap srl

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

#ifndef quantlib_common_i
#define quantlib_common_i

%{
    namespace QuantLib { namespace ext {} }
    namespace ext = QuantLib::ext;
%}
#define SWIG_SHARED_PTR_NAMESPACE ext

%include stl.i
%include exception.i
%include boost_shared_ptr.i

%define QL_TYPECHECK_BOOL       7210    %enddef
%define QL_TYPECHECK_INTEGER       7220    %enddef

%{
// This is necessary to avoid compile failures on 
// GCC 4
// see http://svn.boost.org/trac/boost/ticket/1793

#if defined(NDEBUG)
#define BOOST_DISABLE_ASSERTS 1
#endif

#include <boost/algorithm/string/case_conv.hpp>
#include <limits>
%}

#if defined(SWIGPYTHON)
%typemap(in) std::optional<bool> %{
    if ($input == Py_None)
        $1 = std::nullopt;
    else if (PyBool_Check($input))
        $1 = $input == Py_True;
    else
        SWIG_exception(SWIG_TypeError, "bool expected");
%}
%typecheck (QL_TYPECHECK_BOOL) std::optional<bool> %{
    $1 = (PyBool_Check($input) || $input == Py_None) ? 1 : 0;
%}
%typemap(out) std::optional<bool> %{
    $result = !$1 ? Py_None : *$1 ? Py_True : Py_False;
    Py_INCREF($result);
%}

%typemap(in) std::optional<Integer> %{
    if ($input == Py_None)
        $1 = std::nullopt;
    else if (PyLong_Check($input)) {
        long val = PyLong_AsLong($input);
        if (val == -1 && PyErr_Occurred())
            SWIG_fail;
        if (val < std::numeric_limits<Integer>::min() ||
            val > std::numeric_limits<Integer>::max()) {
            PyErr_SetString(PyExc_OverflowError,
                            "Python int too large to convert to C int");
            SWIG_fail;
        }
        $1 = static_cast<Integer>(val);
    }
    else
        SWIG_exception(SWIG_TypeError, "int expected");
%}
%typecheck (QL_TYPECHECK_INTEGER) std::optional<Integer> %{
    $1 = (PyLong_Check($input) || $input == Py_None) ? 1 : 0;
%}
%typemap(out) std::optional<Integer> %{
    if (!$1) {
        Py_INCREF(Py_None);
        $result = Py_None;
    } else {
        $result = PyLong_FromLong(*$1);
    }
%}
#else
#if defined(SWIGCSHARP)
%typemap(cscode) std::optional<bool> %{
    public static implicit operator OptionalBool(bool b) => new OptionalBool(b);
%}
%typemap(cscode) std::optional<Integer> %{
    public static implicit operator OptionalInteger(int i) => new OptionalInteger(i);
%}
#endif
namespace std {
    template<class T>
    class optional {
      public:
        optional();
        optional(T t);
    };
}
%template(OptionalBool) std::optional<bool>;
%template(OptionalInteger) std::optional<Integer>;
#endif

%{
// generally useful classes
using QuantLib::Error;
using QuantLib::Handle;
using QuantLib::RelinkableHandle;
%}

namespace ext {

    %extend shared_ptr {
        T* operator->() {
            return (*self).operator->();
        }
        #if defined(SWIGPYTHON)
        bool __bool__() {
            return !!(*self);
        }
        #else
        bool isNull() {
            return !(*self);
        }
        #endif
    }
}

#if defined(SWIGCSHARP)
%typemap(csinterfaces) Handle "global::System.IDisposable, global::System.IEquatable<$csclassname>";
%typemap(cscode) Handle %{
  public override bool Equals(object obj) => obj is $csclassname other && this == other;
  public bool Equals($csclassname other) => this == other;
  public override int GetHashCode() => linkHashCode(this);

  public static bool operator==($csclassname lhs, $csclassname rhs) {
    if (object.ReferenceEquals(lhs, rhs))
      return true;
    if (lhs is null || rhs is null)
      return false;
    return linkEquals(lhs, rhs);
  }

  public static bool operator!=($csclassname lhs, $csclassname rhs) => !(lhs == rhs);
%}
#endif

template <class T>
class Handle {
  public:
    Handle();
    explicit Handle(const ext::shared_ptr<T>& p, bool registerAsObserver = true);
    ext::shared_ptr<T> operator->();
    ext::shared_ptr<T> currentLink();
    #if defined(SWIGCSHARP)
    %extend {
        static bool linkEquals(const Handle<T>& lhs, const Handle<T>& rhs) {
            return lhs == rhs;
        }
        static hash_t linkHashCode(const Handle<T>& handle) {
            const ext::shared_ptr<QuantLib::Observable> link = handle;
            return static_cast<hash_t>(std::hash<const void*>()(link.get()));
        }
    }
    #elif defined(SWIGPYTHON) || defined(SWIGJAVA)
    bool operator==(const Handle<T>& other) const;
    bool operator!=(const Handle<T>& other) const;
    %extend {
        hash_t __hash__() const {
            const ext::shared_ptr<QuantLib::Observable> link = *self;
            return static_cast<hash_t>(std::hash<const void*>()(link.get()));
        }
    }
    #endif
    #if defined(SWIGPYTHON)
    %extend {
        bool __bool__() {
            return !self->empty();
        }
    }
    #else
    bool empty();
    #endif
};

template <class T>
class RelinkableHandle : public Handle<T> {
  public:
    RelinkableHandle();
    explicit RelinkableHandle(const ext::shared_ptr<T>& p, bool registerAsObserver = true);
    void linkTo(const ext::shared_ptr<T>& h, bool registerAsObserver = true);
    void reset();
};

%define swigr_list_converter(ContainerRType,
                             ContainerCType, ElemCType)
#if defined(SWIGR)
%Rruntime %{
setMethod('print', 'ContainerCType',
function(x) print(as(x, "ElemCType")))

setAs("ContainerCType", "ElemCType",
function(from) {if (from$size()) from[1:from$size()] else NULL} )

setAs("ElemCType", "ContainerCType",
function(from) { a <- ContainerRType(length(from));
sapply(1:length(from), function(n) {
a[n] <- from[n] } )
a
})
%}
#endif
%enddef

%inline %{
#if defined(SWIGPYTHON)
// This should be Py_hash_t, but SWIG does not know this type.
typedef long hash_t;
#else
typedef int hash_t;
#endif
%}

%define deprecate_feature_with_message(OldName, NewName, Message)
#if defined(SWIGPYTHON)
%pythoncode %{
def OldName(*args, **kwargs):
    from warnings import warn
    warn(#OldName " is deprecated; " Message, FutureWarning, stacklevel=2)
    return NewName(*args, **kwargs)
%}
#endif
%enddef

%define deprecate_feature(OldName, NewName)
deprecate_feature_with_message(OldName, NewName, "use " #NewName)
%enddef

%{
#if defined(SWIGPYTHON)
#include <stdexcept>
#include <string_view>

class PyPtr {
  public:
    static PyPtr fromResult(PyObject* ptr, std::string_view errorMsg) {
        if (!ptr)
            throw std::runtime_error(errorMsg.data());
        return PyPtr(ptr);
    }

    static PyPtr fromBorrowed(PyObject* ptr) {
        Py_INCREF(ptr);
        return PyPtr(ptr);
    }

    static PyPtr fromNew(PyObject* ptr) { return PyPtr(ptr); }

    constexpr PyPtr() noexcept : ptr_(nullptr) {}
    constexpr PyPtr(std::nullptr_t) noexcept : ptr_(nullptr) {}

    PyPtr(const PyPtr& other) noexcept : ptr_(other.ptr_) {
        Py_XINCREF(ptr_);
    }

    PyPtr(PyPtr&& other) noexcept : ptr_(other.release()) {}

    ~PyPtr() {
        Py_XDECREF(ptr_);
    }

    PyPtr& operator=(const PyPtr& other) {
        Py_XINCREF(other.ptr_);
        auto prevPtr = std::exchange(ptr_, other.ptr_);
        Py_XDECREF(prevPtr);
        return *this;
    }

    PyPtr& operator=(PyPtr&& other) {
        auto newPtr = other.release();
        auto prevPtr = std::exchange(ptr_, newPtr);
        Py_XDECREF(prevPtr);
        return *this;
    }

    PyObject* get() const noexcept {
        return ptr_;
    }

    explicit operator bool() const noexcept {
        return ptr_ != nullptr;
    }

    [[nodiscard]] PyObject* release() noexcept {
        return std::exchange(ptr_, nullptr);
    }

    void reset() {
        Py_CLEAR(ptr_);
    }

  private:
    // NOTE: takes ownership of the passed pointer.
    explicit PyPtr(PyObject* ptr) noexcept : ptr_(ptr) {}

    PyObject* ptr_;
};

#define cpp_deprecate_feature(OldName, NewName) \
    PyErr_WarnEx(PyExc_FutureWarning, (#OldName " is deprecated; use " #NewName), 1)
#else
#define cpp_deprecate_feature(OldName, NewName)
#endif
%}

#endif
