/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit originating from   *
 * Simbios, the NIH National Center for Physics-Based Simulation of           *
 * Biological Structures at Stanford, funded under the NIH Roadmap for        *
 * Medical Research, grant U54 GM072970. See https://simtk.org.               *
 *                                                                            *
 * Portions copyright (c) 2015 Stanford University and the Authors.           *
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

#include "CpuTests.h"
#include "TestCustomNonbondedForce.h"

void testSharedExclusions() {
    // Both forces exclude (0, 1).  Only (0, 2) contributes to the interaction group.
    System system;
    for (int i = 0; i < 3; i++)
        system.addParticle(1.0);
    CustomNonbondedForce* custom = new CustomNonbondedForce("f(0)*r");
    Discrete1DFunction* table = new Discrete1DFunction({2});
    custom->addTabulatedFunction("f", table);
    for (CustomNonbondedForce* force : {new CustomNonbondedForce("0"), custom}) {
        system.addForce(force);
        force->setNonbondedMethod(CustomNonbondedForce::CutoffNonPeriodic);
        for (int i = 0; i < 3; i++)
            force->addParticle({});
        force->addExclusion(0, 1);
    }
    custom->addInteractionGroup({0}, {1, 2});
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions({Vec3(), Vec3(0.25, 0, 0), Vec3(0.5, 0, 0)});
    ASSERT_EQUAL_TOL(1.0, context.getState(State::Energy).getPotentialEnergy(), 1e-5);
    // Updating the table rebuilds the interaction groups.
    table->setFunctionParameters({4});
    custom->updateParametersInContext(context);
    ASSERT_EQUAL_TOL(2.0, context.getState(State::Energy).getPotentialEnergy(), 1e-5);
}

void runPlatformTests() {
    testSharedExclusions();
}
