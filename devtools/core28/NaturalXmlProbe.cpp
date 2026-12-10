#include "openmm/State.h"
#include "openmm/System.h"
#include "openmm/serialization/XmlSerializer.h"
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <psapi.h>

class FastPathFile : public std::filebuf {
protected:
    pos_type seekoff(off_type offset, std::ios_base::seekdir direction, std::ios_base::openmode mode) override {
        if (direction == std::ios_base::end) {
            usedLegacyReader = true;
            throw std::runtime_error("XML attempted the whole-document reader");
        }
        return std::filebuf::seekoff(offset, direction, mode);
    }

public:
    bool usedLegacyReader = false;
};

static std::uint64_t digestVectors(std::uint64_t digest, const std::vector<OpenMM::Vec3>& values) {
    for (const OpenMM::Vec3& vector : values) {
        for (int axis = 0; axis < 3; axis++) {
            const double value = vector[axis];
            const auto* bytes = reinterpret_cast<const unsigned char*>(&value);
            for (size_t byte = 0; byte < sizeof(value); byte++)
                digest = (digest ^ bytes[byte])*1099511628211ULL;
        }
    }
    return digest;
}

int main(int argc, char** argv) {
    try {
        if (argc != 3)
            throw std::runtime_error("Usage: NaturalXmlProbe.exe state|system XML_FILE");
        FastPathFile file;
        file.open(argv[2], std::ios_base::in);
        if (!file.is_open())
            throw std::runtime_error("Unable to open XML fixture");
        std::istream input(&file);
        input.exceptions(std::ios_base::badbit);
        const auto start = std::chrono::steady_clock::now();
        const std::string kind(argv[1]);
        std::unique_ptr<OpenMM::State> state;
        std::unique_ptr<OpenMM::System> system;
        if (kind == "state")
            state.reset(OpenMM::XmlSerializer::deserialize<OpenMM::State>(input));
        else if (kind == "system")
            system.reset(OpenMM::XmlSerializer::deserialize<OpenMM::System>(input));
        else
            throw std::runtime_error("Role must be state or system");
        const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        PROCESS_MEMORY_COUNTERS_EX memory{};
        if (!GetProcessMemoryInfo(GetCurrentProcess(), reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&memory), sizeof(memory)))
            throw std::runtime_error("Unable to query process memory");
        if (file.usedLegacyReader)
            throw std::runtime_error("Whole-document XML fallback was used");

        std::cout << "seconds=" << elapsed << " peakPrivateBytes=" << memory.PeakPagefileUsage
                  << " peakWorkingSetBytes=" << memory.PeakWorkingSetSize;
        if (state) {
            const auto digest = digestVectors(digestVectors(digestVectors(14695981039346656037ULL,
                    state->getPositions()), state->getVelocities()), state->getForces());
            std::cout << " particles=" << state->getPositions().size() << " digest=" << std::hex << digest;
        }
        else
            std::cout << " particles=" << system->getNumParticles() << " forces=" << system->getNumForces()
                      << " constraints=" << system->getNumConstraints();
        std::cout << '\n';
        return 0;
    }
    catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
