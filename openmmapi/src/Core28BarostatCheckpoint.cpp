#include "Core28BarostatCheckpoint.h"
#include "openmm/OpenMMException.h"
#include "openmm/internal/MonteCarloAnisotropicBarostatImpl.h"
#include "openmm/internal/MonteCarloBarostatImpl.h"
#include "openmm/internal/MonteCarloFlexibleBarostatImpl.h"
#include "openmm/internal/MonteCarloMembraneBarostatImpl.h"
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <istream>
#include <limits>
#include <ostream>

using namespace OpenMM;
using namespace std;

namespace {

constexpr char magic[] = "\xf8OpenMM-Core28-Barostat";
constexpr uint32_t isotropicVersion = 1;
constexpr uint32_t typedVersion = 2;

enum class Kind : uint32_t { Isotropic = 1, Anisotropic = 2, Flexible = 3, Membrane = 4 };

struct MoveState {
    int32_t attempted, accepted;
    double scale;
};

struct BarostatState {
    int32_t phase;
    array<MoveState, 3> moves;
};

bool readMarker(streambuf& buffer) {
    using Traits = char_traits<char>;
    if (buffer.sgetc() != Traits::to_int_type(magic[0]))
        return false;
    const auto start = buffer.pubseekoff(0, ios::cur, ios::in);
    for (size_t i = 0; i < sizeof(magic)-1; ++i) {
        const auto next = buffer.sbumpc();
        if (Traits::eq_int_type(next, Traits::eof()))
            throw OpenMMException("Truncated Core28 barostat checkpoint header");
        if (!Traits::eq_int_type(next, Traits::to_int_type(magic[i]))) {
            if (start != streampos(-1) && buffer.pubseekpos(start, ios::in) != streampos(-1))
                return false;
            throw OpenMMException("Unknown data at the Core28 barostat checkpoint marker on a non-seekable stream");
        }
    }
    return true;
}

template <class T>
T readValue(streambuf& buffer) {
    T value;
    if (buffer.sgetn(reinterpret_cast<char*>(&value), sizeof(T)) != static_cast<streamsize>(sizeof(T)))
        throw OpenMMException("Truncated Core28 barostat checkpoint record");
    return value;
}

template <class T>
void writeValue(ostream& stream, T value) {
    stream.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

bool validCounter(int32_t value) {
    return value >= 0 && value < numeric_limits<int>::max();
}

} // namespace

struct Core28BarostatCheckpoint::Barostat {
    int32_t index, frequency;
    Kind kind;
    uint32_t mode;
    int& phase;
    int* attempted;
    int* accepted;
    double* scale;

    int moveCount() const {
        return (kind == Kind::Anisotropic || kind == Kind::Membrane) ? 3 : 1;
    }
};

vector<Core28BarostatCheckpoint::Barostat> Core28BarostatCheckpoint::getBarostats(const vector<ForceImpl*>& forces, bool isotropicOnly) {
    vector<Barostat> barostats;
    for (size_t i = 0; i < forces.size(); ++i) {
        const auto index = static_cast<int32_t>(i);
        auto* force = forces[i];
        if (auto* barostat = dynamic_cast<MonteCarloBarostatImpl*>(force))
            barostats.push_back({index, barostat->owner.getFrequency(), Kind::Isotropic, 0,
                    barostat->step, &barostat->numAttempted, &barostat->numAccepted, &barostat->volumeScale});
        else if (isotropicOnly)
            continue;
        else if (auto* barostat = dynamic_cast<MonteCarloAnisotropicBarostatImpl*>(force)) {
            const auto& owner = barostat->owner;
            uint32_t axes = owner.getScaleX() + 2*owner.getScaleY() + 4*owner.getScaleZ();
            barostats.push_back({index, owner.getFrequency(), Kind::Anisotropic, axes,
                    barostat->step, barostat->numAttempted, barostat->numAccepted, barostat->volumeScale});
        }
        else if (auto* barostat = dynamic_cast<MonteCarloFlexibleBarostatImpl*>(force))
            barostats.push_back({index, barostat->owner.getFrequency(), Kind::Flexible, barostat->owner.getScaleMoleculesAsRigid(),
                    barostat->step, &barostat->numAttempted, &barostat->numAccepted, &barostat->lengthScale});
        else if (auto* barostat = dynamic_cast<MonteCarloMembraneBarostatImpl*>(force)) {
            const auto& owner = barostat->owner;
            uint32_t mode = static_cast<uint32_t>(owner.getXYMode()) | (static_cast<uint32_t>(owner.getZMode()) << 16);
            barostats.push_back({index, owner.getFrequency(), Kind::Membrane, mode,
                    barostat->step, barostat->numAttempted, barostat->numAccepted, barostat->volumeScale});
        }
    }
    return barostats;
}

bool Core28BarostatCheckpoint::enabled() {
    const char* value = getenv("OPENMM_CORE28_BAROSTAT_CHECKPOINT");
    return value != nullptr && strcmp(value, "1") == 0;
}

void Core28BarostatCheckpoint::write(ostream& stream, const vector<ForceImpl*>& forces) {
    const auto barostats = getBarostats(forces, false);
    if (barostats.empty())
        return;
    uint32_t version = isotropicVersion;
    for (const auto& barostat : barostats)
        if (barostat.kind != Kind::Isotropic) {
            version = typedVersion;
            break;
        }

    // V1 is still written for isotropic-only systems.  V2 adds type and mode
    // to each record, followed by one or three move states according to type.
    stream.write(magic, sizeof(magic)-1);
    writeValue(stream, version);
    writeValue(stream, static_cast<uint32_t>(barostats.size()));
    for (const auto& barostat : barostats) {
        writeValue(stream, barostat.index);
        writeValue(stream, barostat.frequency);
        if (version == typedVersion) {
            writeValue(stream, static_cast<uint32_t>(barostat.kind));
            writeValue(stream, barostat.mode);
        }
        writeValue(stream, static_cast<int32_t>(barostat.phase));
        for (int i = 0; i < barostat.moveCount(); ++i) {
            writeValue(stream, static_cast<int32_t>(barostat.attempted[i]));
            writeValue(stream, static_cast<int32_t>(barostat.accepted[i]));
            writeValue(stream, barostat.scale[i]);
        }
    }
    if (!stream)
        throw OpenMMException("Could not write the Core28 barostat checkpoint record");
}

void Core28BarostatCheckpoint::load(istream& stream, const vector<ForceImpl*>& forces) {
    auto& buffer = *stream.rdbuf();
    // Inspect the optional marker without changing EOF flags on old files.
    if (!readMarker(buffer))
        return;
    const auto version = readValue<uint32_t>(buffer);
    if (version != isotropicVersion && version != typedVersion)
        throw OpenMMException("Unknown Core28 barostat checkpoint version");
    const auto count = readValue<uint32_t>(buffer);
    // Old V1 files contain only isotropic records, even with other barostats present.
    const auto barostats = getBarostats(forces, version == isotropicVersion);
    if (count == 0 || count != barostats.size())
        throw OpenMMException("Invalid Core28 barostat checkpoint force count");

    vector<BarostatState> states;
    states.reserve(count);
    for (const auto& barostat : barostats) {
        const auto index = readValue<int32_t>(buffer);
        const auto frequency = readValue<int32_t>(buffer);
        if (index != barostat.index || frequency != barostat.frequency)
            throw OpenMMException("Core28 barostat checkpoint force index or frequency does not match the System");
        if (version == typedVersion) {
            const auto kind = readValue<uint32_t>(buffer);
            const auto mode = readValue<uint32_t>(buffer);
            if (kind != static_cast<uint32_t>(barostat.kind) || mode != barostat.mode)
                throw OpenMMException("Core28 barostat checkpoint force type or mode does not match the System");
        }
        BarostatState state{};
        state.phase = readValue<int32_t>(buffer);
        // Disabled barostats and changes to frequency can leave phase >= frequency.
        if (!validCounter(state.phase))
            throw OpenMMException("Invalid Core28 barostat checkpoint phase");
        for (int i = 0; i < barostat.moveCount(); ++i) {
            auto& move = state.moves[i];
            move.attempted = readValue<int32_t>(buffer);
            move.accepted = readValue<int32_t>(buffer);
            move.scale = readValue<double>(buffer);
            if (!validCounter(move.attempted) || move.accepted < 0 || move.accepted > move.attempted ||
                    !isfinite(move.scale) || move.scale < 0)
                throw OpenMMException("Invalid Core28 barostat checkpoint move state");
        }
        states.push_back(state);
    }

    // Commit the barostat fields only after every record has been validated.
    for (size_t record = 0; record < barostats.size(); ++record) {
        const auto& barostat = barostats[record];
        const auto& state = states[record];
        barostat.phase = state.phase;
        for (int i = 0; i < barostat.moveCount(); ++i) {
            barostat.attempted[i] = state.moves[i].attempted;
            barostat.accepted[i] = state.moves[i].accepted;
            barostat.scale[i] = state.moves[i].scale;
        }
    }
}
