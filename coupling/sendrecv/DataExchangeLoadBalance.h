// Copyright (C) 2026 Helmut Schmidt University
// This file is part of the Mamico project. For conditions of distribution
// and use, please see the copyright notice in Mamico's main folder

#ifndef _MOLECULARDYNAMICS_COUPLING_SENDRECV_DATAEXCHANGELOADBALANCE_H_
#define _MOLECULARDYNAMICS_COUPLING_SENDRECV_DATAEXCHANGELOADBALANCE_H_

#include "coupling/sendrecv/DataExchange.h"
#include "coupling/indexing/IndexingService.h"

namespace coupling {
namespace sendrecv {
template <unsigned int dim> class DataExchangeLoadBalance;
}
} // namespace coupling

template <unsigned int dim>
class coupling::sendrecv::DataExchangeLoadBalance : public coupling::sendrecv::DataExchange<coupling::datastructures::CouplingCell<dim>, dim> {
    
};

#endif //_MOLECULARDYNAMICS_COUPLING_SENDRECV_DATAEXCHANGELOADBALANCE_H