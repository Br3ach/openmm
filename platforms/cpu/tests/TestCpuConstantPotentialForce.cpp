/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit.                   *
 * See https://openmm.org/development.                                        *
 *                                                                            *
 * Portions copyright (c) 2025 Stanford University and the Authors.           *
 * Authors: Evan Pretti                                                       *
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

#include "CpuTests.h"
#include "TestConstantPotentialForce.h"
#include "internal/windowsExportPme.h"

extern "C" OPENMM_EXPORT_PME void registerCpuPmeKernelFactories();

void platformInitialize() {
    Platform::registerPlatform(&platform);
    registerCpuPmeKernelFactories();
}

void testSharedExclusions() {
    // Both forces exclude (0, 1).  Only (0, 2) contributes to the interaction group.
    System system;
    ConstantPotentialForce* potential = new ConstantPotentialForce();
    CustomNonbondedForce* custom = new CustomNonbondedForce("f(0)*r");
    system.addForce(potential);
    system.addForce(custom);
    potential->setEwaldErrorTolerance(5e-5);
    custom->setNonbondedMethod(CustomNonbondedForce::CutoffPeriodic);
    custom->setForceGroup(1);
    Discrete1DFunction* table = new Discrete1DFunction({2});
    custom->addTabulatedFunction("f", table);
    for (double charge : {1.0, -1.0, 0.0}) {
        system.addParticle(1.0);
        potential->addParticle(charge);
        custom->addParticle({});
    }
    potential->addException(0, 1, 0);
    custom->addExclusion(0, 1);
    custom->addInteractionGroup({0}, {1, 2});
    vector<Vec3> positions = {Vec3(), Vec3(0.25, 0, 0), Vec3(0.5, 0, 0)};
    compareToReferencePlatform(system, potential, positions);
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    ASSERT_EQUAL_TOL(1.0, context.getState(State::Energy, false, 2).getPotentialEnergy(), TOL);
    // Updating the table rebuilds the interaction groups.
    table->setFunctionParameters({4});
    custom->updateParametersInContext(context);
    ASSERT_EQUAL_TOL(2.0, context.getState(State::Energy, false, 2).getPotentialEnergy(), TOL);
}

void runPlatformTests(ConstantPotentialForce::ConstantPotentialMethod method, bool usePreconditioner) {
    if (method == ConstantPotentialForce::Matrix)
        testSharedExclusions();
    testEnergyConservation(method, usePreconditioner, 10);
    testCompareToReferencePlatform(method, usePreconditioner);
}
