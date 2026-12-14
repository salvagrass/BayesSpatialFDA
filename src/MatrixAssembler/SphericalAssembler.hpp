#include "SPDEAssembler.hpp"

class SphericalAssembler : public SPDEAssembler{
    public:
        using SPDEAssembler::SPDEAssembler;
        
        void assemble_matrices() override;
};