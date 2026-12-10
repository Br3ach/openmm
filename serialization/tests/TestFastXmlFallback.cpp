/* -------------------------------------------------------------------------- *
 * Force-scoped XML fallback regression tests.                                 *
 * -------------------------------------------------------------------------- */
#include "openmm/internal/AssertionUtilities.h"
#include "openmm/CMMotionRemover.h"
#include "openmm/CustomBondForce.h"
#include "openmm/HarmonicBondForce.h"
#include "openmm/NonbondedForce.h"
#include "openmm/System.h"
#include "openmm/serialization/NonbondedForceProxy.h"
#include "openmm/serialization/XmlSerializer.h"
#include <cstdlib>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
using namespace OpenMM;
using namespace std;

namespace {
void fastXml(bool enabled) {
#ifdef _WIN32
    _putenv_s("OPENMM_FAST_XML", enabled ? "1" : "0");
#else
    setenv("OPENMM_FAST_XML", enabled ? "1" : "0", 1);
#endif
}
string serialize(const System& system) {
    fastXml(false);
    stringstream out;
    XmlSerializer::serialize(&system, "System", out);
    return out.str();
}
unique_ptr<System> read(const string& xml, bool fast, bool suffix = true) {
    fastXml(fast);
    stringstream in(xml+(suffix ? "TAIL" : ""));
    unique_ptr<System> result(XmlSerializer::deserialize<System>(in));
    if (fast && suffix) {
        string tail;
        in >> tail;
        ASSERT_EQUAL(string("TAIL"), tail);
    }
    return result;
}
void equivalentWithLocalFallback(const string& xml) {
    unique_ptr<System> stock = read(xml, false, false);
    unique_ptr<System> fast = read(xml, true);
    ASSERT_EQUAL(serialize(*stock), serialize(*fast));
}
void replaceOnce(string& text, const string& oldValue, const string& newValue) {
    size_t at = text.find(oldValue);
    ASSERT(at != string::npos);
    text.replace(at, oldValue.size(), newValue);
}
NonbondedForce* nonbonded() {
    NonbondedForce* force = new NonbondedForce();
    force->addParticle(0.1,0.2,0.3);
    force->addParticle(-0.1,0.2,0.3);
    force->addException(0,1,0,1,0);
    return force;
}
CustomBondForce* custom(int count = 1) {
    CustomBondForce* force = new CustomBondForce("k*(r-0.1)^2");
    force->setName("custom & <escaped> \"force\"");
    force->addPerBondParameter("k");
    for (int i=0; i<count; ++i)
        force->addBond(0,1,vector<double>(1,0.125*(i+1)));
    return force;
}
void testMixedForces() {
    for (int position=0; position<3; ++position) {
        System system;
        system.addParticle(1); system.addParticle(2);
        if (position == 0) system.addForce(custom());
        system.addForce(nonbonded());
        if (position == 1) system.addForce(custom());
        system.addForce(new CMMotionRemover(3));
        if (position == 2) system.addForce(custom());
        equivalentWithLocalFallback(serialize(system));
    }
}
void testKnownForceFallback() {
    System system;
    system.addParticle(1); system.addParticle(2);
    system.addForce(nonbonded());
    system.addForce(new CMMotionRemover(4));
    string original = serialize(system);
    // Direct parser rejects this child only after reading the force arrays.
    string late = original;
    replaceOnce(late,"</Force>","<Unrecognized/>\n</Force>");
    equivalentWithLocalFallback(late);
    // Escaped type names must still go through irrXML's attribute decoding.
    string escaped = original;
    replaceOnce(escaped,"type=\"NonbondedForce\"","type=\"NonbondedForc&#101;\"");
    equivalentWithLocalFallback(escaped);
    string escapedName = original;
    replaceOnce(escapedName,"name=\"NonbondedForce\"","name=\"A&amp;B&#x20;force\"");
    equivalentWithLocalFallback(escapedName);

    System bonds;
    bonds.addParticle(1); bonds.addParticle(2);
    HarmonicBondForce* force = new HarmonicBondForce();
    force->addBond(0,1,0.1,2);
    force->setUsesPeriodicBoundaryConditions(true);
    bonds.addForce(force);
    string noncanonical = serialize(bonds);
    replaceOnce(noncanonical,"usesPeriodic=\"1\"","usesPeriodic=\"2\"");
    equivalentWithLocalFallback(noncanonical);
}
void testLateFallbackAcrossInputBuffers() {
    System system;
    NonbondedForce* force = new NonbondedForce();
    for (int i=0; i<25000; ++i) {
        system.addParticle(1);
        force->addParticle(0.1,0.2,0.3);
    }
    system.addForce(force);
    system.addForce(new CMMotionRemover(4));
    string xml = serialize(system);
    ASSERT(xml.size() > 1024*1024);
    replaceOnce(xml,"</Force>","<Unrecognized/>\n</Force>");
    equivalentWithLocalFallback(xml);
}
void testNonzeroDocumentOffset() {
    System system;
    system.addParticle(1); system.addParticle(2);
    system.addForce(nonbonded()); system.addForce(custom());
    const string xml = serialize(system);
    const string prefix = "unrelated prefix bytes\n";
    stringstream input(prefix+xml+"TAIL");
    input.seekg(prefix.size());
    fastXml(true);
    unique_ptr<System> result(XmlSerializer::deserialize<System>(input));
    string tail;
    input >> tail;
    ASSERT_EQUAL(string("TAIL"),tail);
    ASSERT_EQUAL(xml,serialize(*result));
}
void testLargeSubtreeAndComments() {
    System system;
    system.addParticle(1); system.addParticle(2);
    system.addForce(nonbonded());
    system.addForce(custom(25000));
    system.addForce(new CMMotionRemover(4));
    string xml = serialize(system);
    ASSERT(xml.size() > 1024*1024);
    replaceOnce(xml,"<Bonds>","<Bonds><!-- comment with < and > --><?ignored value?>");
    equivalentWithLocalFallback(xml);
}
class ReplacementNonbondedProxy : public NonbondedForceProxy {
public:
    mutable int calls;
    explicit ReplacementNonbondedProxy(const SerializationProxy* laterProxy = nullptr) :
            calls(0), laterProxy(laterProxy) {}
    void* deserialize(const SerializationNode& node) const override {
        ++calls;
        if (laterProxy != nullptr)
            SerializationProxy::registerProxy(typeid(CMMotionRemover), laterProxy);
        NonbondedForce* force = reinterpret_cast<NonbondedForce*>(NonbondedForceProxy::deserialize(node));
        force->setName("replacement proxy used");
        return force;
    }
private:
    const SerializationProxy* laterProxy;
};
class ProxyGuard {
public:
    explicit ProxyGuard(const SerializationProxy* replacement, const type_info& type = typeid(NonbondedForce)) :
            type(type), original(&SerializationProxy::getProxy(type)) {
        SerializationProxy::registerProxy(type, replacement);
    }
    ~ProxyGuard() { SerializationProxy::registerProxy(type, original); }
private:
    const type_info& type;
    const SerializationProxy* original;
};
void testReplacedProxy() {
    System system;
    system.addParticle(1); system.addParticle(2);
    system.addForce(nonbonded());
    system.addForce(new CMMotionRemover(2));
    string xml = serialize(system);
    ReplacementNonbondedProxy replacement;
    ProxyGuard guard(&replacement);
    unique_ptr<System> result = read(xml,true);
    ASSERT_EQUAL(1,replacement.calls);
    ASSERT_EQUAL(string("replacement proxy used"),result->getForce(0).getName());
}
class ReplacementMotionProxy : public SerializationProxy {
public:
    ReplacementMotionProxy() : SerializationProxy("CMMotionRemover"),
            original(SerializationProxy::getProxy(typeid(CMMotionRemover))) {}
    void serialize(const void* object, SerializationNode& node) const override {
        original.serialize(object, node);
    }
    void* deserialize(const SerializationNode& node) const override {
        unique_ptr<CMMotionRemover> force(static_cast<CMMotionRemover*>(original.deserialize(node)));
        force->setFrequency(25);
        return force.release();
    }
    const SerializationProxy& original;
};
void testProxyRegistrationAndLateFallback() {
    System system;
    system.addParticle(1);
    system.addParticle(2);
    system.addForce(nonbonded());
    system.addForce(new CMMotionRemover(2));
    const string xml = serialize(system);
    ReplacementMotionProxy motion;
    ProxyGuard motionGuard(&motion.original, typeid(CMMotionRemover));
    ReplacementNonbondedProxy nonbondedProxy(&motion);
    ProxyGuard nonbondedGuard(&nonbondedProxy);
    unique_ptr<System> result = read(xml, true);
    ASSERT_EQUAL(1, nonbondedProxy.calls);
    ASSERT_EQUAL(25, dynamic_cast<const CMMotionRemover&>(result->getForce(1)).getFrequency());

    SerializationProxy::registerProxy(typeid(CMMotionRemover), &motion.original);
    string lateFallback = xml;
    replaceOnce(lateFallback, "</System>", "<![CDATA[ignored text]]></System>");
    result = read(lateFallback, true, false);
    ASSERT_EQUAL(2, nonbondedProxy.calls);
    ASSERT_EQUAL(25, dynamic_cast<const CMMotionRemover&>(result->getForce(1)).getFrequency());
}
class ThrowingNonbondedProxy : public NonbondedForceProxy {
public:
    mutable int calls;
    ThrowingNonbondedProxy() : calls(0) {}
    void* deserialize(const SerializationNode&) const override {
        ++calls;
        throw OpenMMException("intentional proxy failure");
    }
};
void testFailingProxyIsNotRetried() {
    System system;
    system.addParticle(1); system.addParticle(2);
    system.addForce(nonbonded());
    string xml = serialize(system);
    ThrowingNonbondedProxy replacement;
    ProxyGuard guard(&replacement);
    bool threw = false;
    try {
        read(xml,true);
    }
    catch (const OpenMMException& e) {
        threw = true;
        ASSERT_EQUAL(string("intentional proxy failure"),string(e.what()));
    }
    ASSERT(threw);
    ASSERT_EQUAL(1,replacement.calls);
}
class FailingSubtreeSeekBuf : public stringbuf {
public:
    explicit FailingSubtreeSeekBuf(const string& value) : stringbuf(value,ios::in), failed(false) {}
    bool failed;
protected:
    pos_type seekpos(pos_type position, ios_base::openmode mode) override {
        // Root rewinds remain available, but a force-local rewind is denied.
        if (position > pos_type(0)) {
            failed = true;
            return pos_type(off_type(-1));
        }
        return stringbuf::seekpos(position,mode);
    }
};
void testFailedLocalRewind() {
    System system;
    system.addParticle(1); system.addParticle(2);
    system.addForce(nonbonded()); system.addForce(custom());
    const string canonical = serialize(system);
    string xml = canonical;
    // Opaque rewinds go to the refill start. Put the forces in a later refill.
    replaceOnce(xml, "<Forces>", "<Forces>"+string(1024*1024, ' '));
    fastXml(true);
    FailingSubtreeSeekBuf buffer(xml);
    istream input(&buffer);
    unique_ptr<System> result(XmlSerializer::deserialize<System>(input));
    ASSERT(buffer.failed);
    ASSERT_EQUAL(canonical,serialize(*result));
}
#ifdef _WIN32
void testTextModeRewindAcrossRefills() {
    System system;
    for (int i = 0; i < 20000; i++)
        system.addParticle(1.0);
    auto* force = new NonbondedForce();
    for (int i = 0; i < system.getNumParticles(); i++)
        force->addParticle(0.1, 0.2, 0.3);
    system.addForce(force);
    system.addForce(custom());
    const string canonical = serialize(system);
    ASSERT(canonical.find("type=\"CustomBondForce\"") > 1024*1024);
    const char* path = "fastxml-force-rewind-crlf.xml";
    struct RemoveFile {
        const char* path;
        ~RemoveFile() { std::remove(path); }
    } cleanup{path};
    {
        // Windows text output expands the newlines into CRLF.
        ofstream output(path);
        output << canonical << "TRAIL\nNEXT\n";
        ASSERT(output.good());
    }
    ifstream input(path);
    fastXml(true);
    unique_ptr<System> result(XmlSerializer::deserialize<System>(input));
    string first, second;
    input >> first >> second;
    ASSERT_EQUAL(string("TRAIL"), first);
    ASSERT_EQUAL(string("NEXT"), second);
    ASSERT_EQUAL(canonical, serialize(*result));
}
#endif
}
int main() {
    try {
        testMixedForces();
        testKnownForceFallback();
        testLargeSubtreeAndComments();
        testLateFallbackAcrossInputBuffers();
        testNonzeroDocumentOffset();
        testReplacedProxy();
        testProxyRegistrationAndLateFallback();
        testFailingProxyIsNotRetried();
        testFailedLocalRewind();
#ifdef _WIN32
        testTextModeRewindAcrossRefills();
#endif
    }
    catch (const exception& e) {
        cerr << "exception: " << e.what() << endl;
        return 1;
    }
    cout << "Done" << endl;
    return 0;
}
