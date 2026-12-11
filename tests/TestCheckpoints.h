/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit originating from   *
 * Simbios, the NIH National Center for Physics-Based Simulation of           *
 * Biological Structures at Stanford, funded under the NIH Roadmap for        *
 * Medical Research, grant U54 GM072970. See https://simtk.org.               *
 *                                                                            *
 * Portions copyright (c) 2012-2024 Stanford University and the Authors.      *
 * Authors: Peter Eastman                                                     *
 * Contributors:                                                              *
 *                                                                            *
 * Permission is hereby granted, free of charge, to any person obtaining a    *
 * copy of this software and associated documentation files (the "Software"), *
 * to deal in the Software without restriction, including without limitation  *
 * the rights to use, copy, modify, merge, publish, distribute, sublicense,   *
 * and/or sell copies of the Software, and to permit persons to whom the      *
 * Software is furnished to do so, subject to the following conditions:       *
 *                                                                            *
 * The above copyright notice and this permission notice shall be included in *
 * all copies or substantial portions of the Software.                        *
 *                                                                            *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR *
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,   *
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL    *
 * THE AUTHORS, CONTRIBUTORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,    *
 * DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR      *
 * OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE  *
 * USE OR OTHER DEALINGS IN THE SOFTWARE.                                     *
 * -------------------------------------------------------------------------- */

#include "openmm/internal/AssertionUtilities.h"
#include "openmm/AndersenThermostat.h"
#include "openmm/Context.h"
#include "openmm/internal/ContextImpl.h"
#include "openmm/LangevinIntegrator.h"
#include "openmm/LangevinMiddleIntegrator.h"
#include "openmm/NonbondedForce.h"
#include "openmm/System.h"
#include "openmm/VerletIntegrator.h"
#include "sfmt/SFMT.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>

using namespace OpenMM;
using namespace std;

const double TOL = 1e-5;

void compareStates(State& s1, State& s2) {
    ASSERT_EQUAL_TOL(s1.getTime(), s2.getTime(), TOL);
    int numParticles = s1.getPositions().size();
    for (int i = 0; i < numParticles; i++) {
        ASSERT_EQUAL_VEC(s1.getPositions()[i], s2.getPositions()[i], TOL);
        ASSERT_EQUAL_VEC(s1.getVelocities()[i], s2.getVelocities()[i], TOL);
        Vec3 a1, b1, c1, a2, b2, c2;
        s1.getPeriodicBoxVectors(a1, b1, c1);
        s2.getPeriodicBoxVectors(a2, b2, c2);
        ASSERT_EQUAL_VEC(a1, a2, TOL);
        ASSERT_EQUAL_VEC(b1, b2, TOL);
        ASSERT_EQUAL_VEC(c1, c2, TOL);
        for (map<string, double>::const_iterator iter = s1.getParameters().begin(); iter != s1.getParameters().end(); ++iter)
            ASSERT_EQUAL(iter->second, (*s2.getParameters().find(iter->first)).second);
    }
}

void testSetState() {
    const int numParticles = 10;
    const double boxSize = 3.0;
    const double temperature = 200.0;
    System system;
    system.addForce(new AndersenThermostat(0.0, 100.0));
    NonbondedForce* nonbonded = new NonbondedForce();
    system.addForce(nonbonded);
    nonbonded->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    vector<Vec3> positions(numParticles);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numParticles; i++) {
        system.addParticle(1.0);
        nonbonded->addParticle(i%2 == 0 ? 0.1 : -0.1, 0.2, 0.1);
        positions[i] = Vec3(boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt));
    }
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    context.setPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));
    context.setParameter(AndersenThermostat::Temperature(), temperature);
    
    // Run for a little while.
    
    integrator.step(100);
    
    // Record the current state.
    
    State s1 = context.getState(State::Positions | State::Velocities | State::Parameters);
    
    // Continue the simulation for a few more steps and record a partial state.
    
    integrator.step(10);
    State s2 = context.getState(State::Positions);
    
    // Restore the original state and see if everything gets restored correctly.
    
    context.setPeriodicBoxVectors(Vec3(2*boxSize, 0, 0), Vec3(0, 2*boxSize, 0), Vec3(0, 0, 2*boxSize));
    context.setParameter(AndersenThermostat::Temperature(), temperature+10);
    context.setState(s1);
    State s3 = context.getState(State::Positions | State::Velocities | State::Parameters);
    compareStates(s1, s3);
    
    // Set the partial state and see if the correct things were set.
    
    context.setState(s2);
    State s4 = context.getState(State::Positions | State::Velocities | State::Parameters);
    for (int i = 0; i < numParticles; i++) {
        ASSERT_EQUAL_VEC(s2.getPositions()[i], s4.getPositions()[i], TOL);
        ASSERT_EQUAL_VEC(s1.getVelocities()[i], s4.getVelocities()[i], TOL);
    }
}

void testMultipleDevices() {
    const int numParticles = 100;
    const double boxSize = 5.0;
    const double temperature = 200.0;
    System system;
    system.addForce(new AndersenThermostat(0.0, 100.0));
    NonbondedForce* nonbonded = new NonbondedForce();
    system.addForce(nonbonded);
    nonbonded->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    vector<Vec3> positions(numParticles);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numParticles; i++) {
        system.addParticle(1.0);
        nonbonded->addParticle(i%2 == 0 ? 0.1 : -0.1, 0.2, 0.1);
        bool clash;
        do {
            clash = false;
            positions[i] = Vec3(boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt));
            for (int j = 0; j < i; j++) {
                Vec3 delta = positions[i]-positions[j];
                if (sqrt(delta.dot(delta)) < 0.1)
                    clash = true;
            }
        } while (clash);
    }
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    context.setPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));
    context.setParameter(AndersenThermostat::Temperature(), temperature);
    
    // Run for a little while.
    
    integrator.step(100);
    
    // Record the current state and make a checkpoint.
    
    State s1 = context.getState(State::Positions | State::Velocities | State::Parameters);
    stringstream stream1(ios_base::out | ios_base::in | ios_base::binary);
    context.createCheckpoint(stream1);
    
    // Continue the simulation for a few more steps and record the state again.
    
    integrator.step(10);
    State s2 = context.getState(State::Positions | State::Velocities | State::Parameters);
    
    // Restore from the checkpoint and see if everything gets restored correctly.
    
    context.setPeriodicBoxVectors(Vec3(2*boxSize, 0, 0), Vec3(0, 2*boxSize, 0), Vec3(0, 0, 2*boxSize));
    context.setParameter(AndersenThermostat::Temperature(), temperature+10);
    context.loadCheckpoint(stream1);
    State s3 = context.getState(State::Positions | State::Velocities | State::Parameters);
    compareStates(s1, s3);
    
    // Now simulate from there and see if the trajectory is identical.
    
    integrator.step(10);
    State s4 = context.getState(State::Positions | State::Velocities | State::Parameters);
    compareStates(s2, s4);
    
    // Create a new Context that uses multiple devices.

    map<string, string> props;
    try {
        string deviceIndex = platform.getPropertyValue(context, "DeviceIndex");
        props["DeviceIndex"] = deviceIndex+","+deviceIndex;
    }
    catch (OpenMMException& ex) {
        // This platform doesn't have a DeviceIndex property.
    }
    VerletIntegrator integrator2(0.001);
    Context context2(system, integrator2, platform, props);
    context2.setPositions(positions);
    context2.setPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));
    context2.setParameter(AndersenThermostat::Temperature(), temperature);
    
    // Now repeat all of the above tests with it.

    integrator2.step(100);
    State s5 = context2.getState(State::Positions | State::Velocities | State::Parameters);
    stringstream stream2(ios_base::out | ios_base::in | ios_base::binary);
    context2.createCheckpoint(stream2);
    integrator2.step(10);
    State s6 = context2.getState(State::Positions | State::Velocities | State::Parameters);
    context2.setPeriodicBoxVectors(Vec3(2*boxSize, 0, 0), Vec3(0, 2*boxSize, 0), Vec3(0, 0, 2*boxSize));
    context2.setParameter(AndersenThermostat::Temperature(), temperature+10);
    context2.loadCheckpoint(stream2);
    State s7 = context2.getState(State::Positions | State::Velocities | State::Parameters);
    compareStates(s5, s7);
    integrator2.step(10);
    State s8 = context2.getState(State::Positions | State::Velocities | State::Parameters);
    compareStates(s6, s8);
    
    // See if a checkpoint created from one Context can be loaded into a different one.
    
    VerletIntegrator integrator3(0.001);
    Context context3(system, integrator3, platform);
    stream1.seekg(0, stream1.beg);
    context3.loadCheckpoint(stream1);
    State s9 = context3.getState(State::Positions | State::Velocities | State::Parameters | State::Energy);
    compareStates(s1, s9);
}

void testLangevin() {
    const int numParticles = 10;
    const double boxSize = 3.0;
    System system;
    NonbondedForce* nonbonded = new NonbondedForce();
    system.addForce(nonbonded);
    nonbonded->setNonbondedMethod(NonbondedForce::CutoffPeriodic);
    vector<Vec3> positions(numParticles);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(0, sfmt);
    for (int i = 0; i < numParticles; i++) {
        system.addParticle(1.0);
        nonbonded->addParticle(i%2 == 0 ? 0.1 : -0.1, 0.2, 0.1);
        positions[i] = Vec3(boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt), boxSize*genrand_real2(sfmt));
    }
    LangevinIntegrator integrator(300.0, 1.0, 0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    context.setPeriodicBoxVectors(Vec3(boxSize, 0, 0), Vec3(0, boxSize, 0), Vec3(0, 0, boxSize));

    // Run for a little while.

    integrator.step(100);

    // Record the current state and make a checkpoint.

    State s1 = context.getState(State::Positions | State::Velocities | State::Parameters);
    stringstream stream1(ios_base::out | ios_base::in | ios_base::binary);
    context.createCheckpoint(stream1);

    // Continue the simulation for a few more steps and record the state again.

    integrator.step(10);
    State s2 = context.getState(State::Positions | State::Velocities | State::Parameters);

    // Restore from the checkpoint and see if everything gets restored correctly.

    context.setPeriodicBoxVectors(Vec3(2*boxSize, 0, 0), Vec3(0, 2*boxSize, 0), Vec3(0, 0, 2*boxSize));
    context.loadCheckpoint(stream1);
    State s3 = context.getState(State::Positions | State::Velocities | State::Parameters);
    compareStates(s1, s3);

    // Now simulate from there and see if the trajectory is identical.

    integrator.step(10);
    State s4 = context.getState(State::Positions | State::Velocities | State::Parameters);
    compareStates(s2, s4);
}

static void assertExactCheckpointVectors(const vector<Vec3>& expected, const vector<Vec3>& found, const string& quantity, long long step) {
    ASSERT_EQUAL(expected.size(), found.size());
    for (size_t i = 0; i < expected.size(); i++)
        for (int j = 0; j < 3; j++)
            if (!std::isfinite(expected[i][j]) || expected[i][j] != found[i][j]) {
                stringstream message;
                message << quantity << " differ at step " << step << ", particle " << i << ", component " << j
                        << std::setprecision(17) << ": expected " << expected[i][j] << ", found " << found[i][j];
                throw OpenMMException(message.str());
            }
}

static void assertExactCheckpointState(const State& expected, const State& found) {
    const long long step = expected.getStepCount();
    ASSERT_EQUAL(step, found.getStepCount());
    ASSERT_EQUAL(expected.getTime(), found.getTime());
    vector<Vec3> expectedBox(3), foundBox(3);
    expected.getPeriodicBoxVectors(expectedBox[0], expectedBox[1], expectedBox[2]);
    found.getPeriodicBoxVectors(foundBox[0], foundBox[1], foundBox[2]);
    assertExactCheckpointVectors(expectedBox, foundBox, "Box vectors", step);
    assertExactCheckpointVectors(expected.getPositions(), found.getPositions(), "Positions", step);
    assertExactCheckpointVectors(expected.getVelocities(), found.getVelocities(), "Velocities", step);
    assertExactCheckpointVectors(expected.getForces(), found.getForces(), "Forces", step);
}

struct CheckpointTestPlatformAccess : Platform {
    template <class BackendPlatform>
    static typename BackendPlatform::PlatformData& getData(Context& context) {
        ContextImpl& (Platform::*getImpl)(Context&) const = &CheckpointTestPlatformAccess::getContextImpl;
        auto& impl = (context.getPlatform().*getImpl)(context);
        return *static_cast<typename BackendPlatform::PlatformData*>(impl.getPlatformData());
    }
};

// Use a periodic system with nontrivial padded neighbor lists.  Test a reader
// that already built a list, then compare a continuation without force queries.
template <class BackendPlatform>
void testNeighborListCheckpoint() {
    const int side = 16;
    const double spacing = 0.32;
    const double box = side*spacing;
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(box, 0, 0), Vec3(0, box, 0), Vec3(0, 0, box));
    auto* nonbonded = new NonbondedForce();
    system.addForce(nonbonded);
    nonbonded->setNonbondedMethod(NonbondedForce::PME);
    nonbonded->setCutoffDistance(1.0);
    OpenMM_SFMT::SFMT sfmt;
    init_gen_rand(2920, sfmt);
    vector<Vec3> positions;
    for (int x = 0; x < side; x++)
        for (int y = 0; y < side; y++)
            for (int z = 0; z < side; z++) {
                system.addParticle(20.0);
                nonbonded->addParticle((x+y+z)%2 == 0 ? 0.15 : -0.15, 0.30, 0.08);
                const double dx = 0.04*genrand_real2(sfmt)-0.02;
                const double dy = 0.04*genrand_real2(sfmt)-0.02;
                const double dz = 0.04*genrand_real2(sfmt)-0.02;
                positions.emplace_back(x*spacing+dx, y*spacing+dy, z*spacing+dz);
            }

    // Keep the requested test precision, including OpenCL devices that only
    // support single precision.  An exact comparison uses one device.
    const string device = platform.getPropertyDefaultValue("DeviceIndex");
    map<string, string> properties{{"DeviceIndex", device.substr(0, device.find(','))}, {"UseCpuPme", "false"}};
    const auto& names = platform.getPropertyNames();
    if (find(names.begin(), names.end(), "DeterministicForces") != names.end())
        properties["DeterministicForces"] = "true";

    LangevinMiddleIntegrator writerIntegrator(200, 1, 0.002);
    writerIntegrator.setRandomNumberSeed(49);
    Context writer(system, writerIntegrator, platform, properties);
    writer.setPositions(positions);
    writer.setVelocitiesToTemperature(200, 113);
    writerIntegrator.step(50);

    const int fields = State::Positions | State::Velocities | State::Forces;
    {
        LangevinMiddleIntegrator readerIntegrator(200, 1, 0.002);
        readerIntegrator.setRandomNumberSeed(49);
        Context reader(system, readerIntegrator, platform, properties);
        reader.setPositions(positions);
        reader.setVelocitiesToTemperature(200, 527);
        readerIntegrator.step(10);
        for (int i = 0; i < 20; i++) {
            writerIntegrator.step(2);
            stringstream checkpoint(ios_base::out | ios_base::in | ios_base::binary);
            writer.createCheckpoint(checkpoint);
            reader.loadCheckpoint(checkpoint);
            assertExactCheckpointState(writer.getState(fields), reader.getState(fields));
        }
    }

    writerIntegrator.step(1);
    stringstream checkpoint(ios_base::out | ios_base::in | ios_base::binary);
    writer.createCheckpoint(checkpoint);
    LangevinMiddleIntegrator readerIntegrator(200, 1, 0.002);
    readerIntegrator.setRandomNumberSeed(49);
    Context reader(system, readerIntegrator, platform, properties);
    reader.loadCheckpoint(checkpoint);
    writerIntegrator.step(100);
    readerIntegrator.step(100);
    assertExactCheckpointState(writer.getState(fields), reader.getState(fields));

    auto& writerComputeContext = *CheckpointTestPlatformAccess::getData<BackendPlatform>(writer).contexts.at(0);
    auto& readerComputeContext = *CheckpointTestPlatformAccess::getData<BackendPlatform>(reader).contexts.at(0);
    for (bool queueInWriter : {true, false}) {
        // Consume any reorder requested by the preceding force query first.
        writerIntegrator.step(1);
        readerIntegrator.step(1);
        const auto orderBeforeSave = writerComputeContext.getAtomIndex();
        (queueInWriter ? writerComputeContext : readerComputeContext).forceReorder();
        stringstream pendingCheckpoint(ios_base::out | ios_base::in | ios_base::binary);
        writer.createCheckpoint(pendingCheckpoint);
        reader.loadCheckpoint(pendingCheckpoint);
        ASSERT_EQUAL_CONTAINERS(orderBeforeSave, writerComputeContext.getAtomIndex());
        ASSERT_EQUAL(writerComputeContext.getStepsSinceReorder(), readerComputeContext.getStepsSinceReorder());
        writerIntegrator.step(1);
        readerIntegrator.step(1);
        if (queueInWriter)
            ASSERT_EQUAL(0, writerComputeContext.getStepsSinceReorder());
        ASSERT_EQUAL(writerComputeContext.getStepsSinceReorder(), readerComputeContext.getStepsSinceReorder());
        assertExactCheckpointState(writer.getState(fields), reader.getState(fields));
    }
}

void runPlatformTests();

int main(int argc, char* argv[]) {
    try {
        initializeTests(argc, argv);
        testSetState();
        testMultipleDevices();
        testLangevin();
        runPlatformTests();
    }
    catch(const exception& e) {
        cout << "exception: " << e.what() << endl;
        return 1;
    }
    cout << "Done" << endl;
    return 0;
}
