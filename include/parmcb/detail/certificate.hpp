#ifndef PARMCB_DETAIL_CERTIFICATE_HPP_
#define PARMCB_DETAIL_CERTIFICATE_HPP_

//    Copyright (C) Dimitrios Michail 2019 - 2026.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          https://www.boost.org/LICENSE_1_0.txt)

#include <iterator>
#include <type_traits>

namespace parmcb {

namespace detail {

/**
 * The output iterator of the certificate when it is not wanted. Everything which is assigned to it is ignored, and
 * the algorithms test for the type at compile time, so that without a certificate the code which makes it is not
 * generated and the algorithms are the same as the ones which have no certificate.
 */
struct NoCertificate {
    typedef std::output_iterator_tag iterator_category;
    typedef void value_type;
    typedef void difference_type;
    typedef void pointer;
    typedef void reference;

    template<class T>
    NoCertificate &operator=(T &&) {
        return *this;
    }
    NoCertificate &operator*() {
        return *this;
    }
    NoCertificate &operator++() {
        return *this;
    }
    NoCertificate operator++(int) {
        return *this;
    }
};

/** Is a certificate wanted? */
template<class CertificateOutputIterator>
struct certificate_enabled: std::integral_constant<bool,
        !std::is_same<typename std::decay<CertificateOutputIterator>::type, NoCertificate>::value> {
};

} // detail

} // parmcb

#endif
