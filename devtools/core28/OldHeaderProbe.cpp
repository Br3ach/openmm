#include "openmm/Context.h"
#include "openmm/CustomExternalForce.h"
#include "openmm/Platform.h"
#include "openmm/State.h"
#include "openmm/System.h"
#include "openmm/VerletIntegrator.h"
#include "openmm/serialization/SerializationNode.h"
#include "openmm/serialization/XmlSerializer.h"
#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>
#define WIN32_LEAN_AND_MEAN
#include <windows.h>

using namespace OpenMM;

static void require(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

int main() {
    try {
        static_assert(sizeof(State) == 288, "Unexpected 8.3.1 x64 State layout");
        static_assert(sizeof(SerializationNode) == 72, "Unexpected 8.3.1 x64 SerializationNode layout");

        System system;
        system.addParticle(1.0);
        auto* force = new CustomExternalForce("lambda*x");
        force->addGlobalParameter("lambda", 2.0);
        force->addParticle(0);
        system.addForce(force);
        VerletIntegrator integrator(0.001);
        Context context(system, integrator, Platform::getPlatformByName("Reference"));
        context.setPositions({Vec3(0.25, 0.5, 0.75)});
        context.setVelocities({Vec3(0.1, 0.2, 0.3)});
        const State state = context.getState(31, false, -1);
        State copied(state);
        const State moved(std::move(copied));
        require(moved.getPositions().at(0)[0] == 0.25, "State positions");
        require(moved.getVelocities().at(0)[1] == 0.2, "State velocities");
        require(moved.getForces().at(0)[0] == -2.0, "State forces");
        require(moved.getPotentialEnergy() == 0.5, "State potential energy");
        require(moved.getParameters().at("lambda") == 2.0, "State parameters");

        SerializationNode node;
        auto& properties = node.setStringProperty("first", "value").getProperties();
        node.setIntProperty("second", 17);
        require(properties.at("first") == "value" && properties.at("second") == "17",
                "Property reference lifetime");
        const SerializationProxy& proxy = SerializationProxy::getProxy(typeid(State));
        SerializationNode stateNode;
        stateNode.setName("State");
        proxy.serialize(&state, stateNode);
        require(stateNode.getChildNode("Forces").getChildren().size() == 1, "Incomplete direct State proxy");

        std::stringstream xml;
        XmlSerializer::serialize(&state, "State", xml);
        std::unique_ptr<State> decoded(XmlSerializer::deserialize<State>(xml));
        require(decoded->getDataTypes() == state.getDataTypes(), "XML changed State flags");
        require(decoded->getVelocities() == state.getVelocities(), "XML changed velocities");
        require(decoded->getPositions() == state.getPositions(), "XML changed positions");
        require(decoded->getForces() == state.getForces(), "XML changed forces");

        wchar_t module[MAX_PATH];
        const HMODULE openmm = GetModuleHandleW(L"OpenMM.dll");
        const DWORD length = openmm == nullptr ? 0 : GetModuleFileNameW(openmm, module, MAX_PATH);
        require(length != 0 && length < MAX_PATH, "Unable to identify OpenMM.dll");
        std::wcout << L"OpenMM.dll = " << module << L'\n';
        return 0;
    }
    catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
