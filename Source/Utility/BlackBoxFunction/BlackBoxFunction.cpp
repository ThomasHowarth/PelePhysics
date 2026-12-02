#include <AMReX_ParmParse.H>
#include "NeuralNetHomerolled.H"
#include "Table.H"

namespace pele::physics {
// Need to instantiate these so Factory picks them up
NeuralNetFunctionParams dummy_1;
TabulatedFunctionParams dummy_2;
} // namespace pele::physics
