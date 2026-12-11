#ifndef OPENMM_CORE28_BAROSTAT_CHECKPOINT_H_
#define OPENMM_CORE28_BAROSTAT_CHECKPOINT_H_

#include <iosfwd>
#include <vector>

namespace OpenMM {

class ForceImpl;

// The optional trailer follows the native platform and integrator records on a
// dedicated checkpoint stream. It does not change the ForceImpl ABI.
struct Core28BarostatCheckpoint {
    static bool enabled();
    static void write(std::ostream& stream, const std::vector<ForceImpl*>& forces);
    static void load(std::istream& stream, const std::vector<ForceImpl*>& forces);

private:
    struct Barostat;
    static std::vector<Barostat> getBarostats(const std::vector<ForceImpl*>& forces, bool isotropicOnly);
};

} // namespace OpenMM

#endif
