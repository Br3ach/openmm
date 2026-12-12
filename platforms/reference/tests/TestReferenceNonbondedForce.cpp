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

#include "ReferenceTests.h"
#include "TestNonbondedForce.h"
#include "openmm/OpenMMException.h"

static void testExceptionValidation() {
    System system;
    NonbondedForce* force = new NonbondedForce();
    system.addForce(force);
    for (int i = 0; i < 5; i++) {
        system.addParticle(1.0);
        force->addParticle(0.0, 1.0, 0.0);
    }
    for (int i = 0; i < 4; i++)
        force->addException(i, i+1, 0.0, 1.0, 0.0);
    auto expectError = [&](const string& expected) {
        VerletIntegrator integrator(0.001);
        try {
            Context context(system, integrator, platform);
        }
        catch (const OpenMMException& error) {
            ASSERT_EQUAL(expected, string(error.what()));
            return;
        }
        throw runtime_error("Expected Context construction to fail: "+expected);
    };

    // Editing an exception can introduce a duplicate even in a sorted list.
    force->setExceptionParameters(3, 2, 3, 0.0, 1.0, 0.0);
    expectError("NonbondedForce: Multiple exceptions are specified for particles 2 and 3");

    // The first duplicate in input order wins, even if a smaller pair repeats
    // later.  Preserve the reported orientation and check duplicates before sigma.
    force->setExceptionParameters(0, 3, 4, 0.0, 1.0, 0.0);
    force->setExceptionParameters(2, 4, 3, 0.0, -1.0, 0.0);
    force->setExceptionParameters(3, 1, 2, 0.0, 1.0, 0.0);
    expectError("NonbondedForce: Multiple exceptions are specified for particles 4 and 3");

    // Invalid earlier entries must still take precedence over a later duplicate.
    force->setExceptionParameters(1, 1, 2, 0.0, 1.0, -1.0);
    expectError("NonbondedForce: epsilon for an exception cannot be negative");
    force->setExceptionParameters(1, 1, 5, 0.0, 1.0, -1.0);
    expectError("NonbondedForce: Illegal particle index for an exception: 5");
}

void runPlatformTests() {
    testExceptionValidation();
}
