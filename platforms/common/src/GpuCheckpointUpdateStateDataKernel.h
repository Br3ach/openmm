#ifndef OPENMM_GPU_CHECKPOINT_UPDATE_STATE_DATA_KERNEL_H_
#define OPENMM_GPU_CHECKPOINT_UPDATE_STATE_DATA_KERNEL_H_

#include "openmm/common/CommonKernels.h"
#include <istream>
#include <ostream>

namespace OpenMM {

/**
 * Use the backend's ordinary checkpoint format, but ensure the first force
 * evaluation after a save or load builds a list from the checkpointed positions.
 */
template <class BackendContext>
class GpuCheckpointUpdateStateDataKernel final : public CommonUpdateStateDataKernel {
public:
    GpuCheckpointUpdateStateDataKernel(const std::string& name, const Platform& platform, BackendContext& computeContext) :
            CommonUpdateStateDataKernel(name, platform, computeContext), computeContext(computeContext) {
    }

    void createCheckpoint(ContextImpl& context, std::ostream& stream) override {
        CommonUpdateStateDataKernel::createCheckpoint(context, stream);
        if (stream)
            resetNeighborLists();
    }

    void loadCheckpoint(ContextImpl& context, std::istream& stream) override {
        CommonUpdateStateDataKernel::loadCheckpoint(context, stream);
        if (stream)
            resetNeighborLists();
    }

private:
    void resetNeighborLists() {
        // All device contexts returned here belong to the same backend.
        for (auto* device : computeContext.getAllContexts()) {
            auto& nonbonded = static_cast<BackendContext&>(*device).getNonbondedUtilities();
            nonbonded.forceRebuildNeighborList = true;
            nonbonded.tilesAfterReorder = 0;
        }
    }

    BackendContext& computeContext;
};

} // namespace OpenMM

#endif
