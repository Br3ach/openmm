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
#include "TestNonbondedForce.h"

void testSharedExclusions() {
    // Both forces must apply their own direct-space PME correction for the same excluded pair.
    System system;
    system.addParticle(1.0);
    system.addParticle(1.0);
    for (double charge : {1.0, 2.0}) {
        NonbondedForce* force = new NonbondedForce();
        system.addForce(force);
        force->setNonbondedMethod(NonbondedForce::PME);
        force->setPMEParameters(2.0, 16, 16, 16);
        force->setReciprocalSpaceForceGroup(1);
        force->addParticle(charge, 1, 0);
        force->addParticle(-charge, 1, 0);
        force->addException(0, 1, 0, 1, 0);
    }
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions({Vec3(), Vec3(0.5, 0, 0)});
    double energy = context.getState(State::Energy, false, 1).getPotentialEnergy();
    ASSERT_EQUAL_TOL(ONE_4PI_EPS0*(1.0+4.0)*erf(2.0*0.5)/0.5, energy, TOL);
}

void testMovedPair(bool periodic) {
    // Both particles move just over half the neighbor list padding.  Their
    // nearest images enter the cutoff, so the list must be rebuilt.
    System system;
    system.setDefaultPeriodicBoxVectors(Vec3(12, 0, 0), Vec3(0, 12, 0), Vec3(3, 0, 12));
    NonbondedForce* force = new NonbondedForce();
    system.addForce(force);
    force->setNonbondedMethod(periodic ? NonbondedForce::CutoffPeriodic : NonbondedForce::CutoffNonPeriodic);
    force->setCutoffDistance(1.0);
    force->setUseDispersionCorrection(false);
    vector<Vec3> positions;
    for (int i = 0; i < 64; i++) {
        system.addParticle(1.0);
        force->addParticle(i < 2 ? 1 : 0, 0.2, 0);
        // Separate the two clusters so the pair isn't already in a shared block.
        double x = (i%2 ? -1 : 1)*(0.8+0.01*(i/2%4));
        positions.push_back(Vec3(x, 0.01*(i/8%4), 0.01*(i/32)));
    }
    positions[0] = Vec3(0.63, 0, 0);
    positions[1] = Vec3(periodic ? 11.37 : -0.63, 0, 0);
    VerletIntegrator integrator(0.001);
    Context context(system, integrator, platform);
    context.setPositions(positions);
    ASSERT_EQUAL(0.0, context.getState(State::Energy).getPotentialEnergy());
    positions[0][0] -= 0.145;
    positions[1][0] += 0.145;
    context.setPositions(positions);
    State moved = context.getState(State::Forces);
    context.reinitialize();
    context.setPositions(positions);
    State fresh = context.getState(State::Forces);
    ASSERT(fresh.getForces()[0][0] > 0);
    ASSERT_EQUAL_VEC(fresh.getForces()[0], moved.getForces()[0], TOL);
}

void runPlatformTests() {
    testMovedPair(false);
    testMovedPair(true);
    testSharedExclusions();
    testHugeSystem();
}
