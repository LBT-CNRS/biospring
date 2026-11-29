#include <gtest/gtest.h>

#include "TempPath.h"
#include "configuration/Configuration.hpp"
#include "configuration/SafeConfigurationReader.hpp"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

using namespace biospring::configuration;

TEST(Configuration, assignement_operator)
{
    Configuration source;

    // Sets every source parameter to non-default values.
    source.sim.nbsteps = 100;
    source.sim.timestep = 0.1;
    source.sim.samplerate = 20;

    source.steric.enable = true;
    source.steric.gridscale = 0.3;
    source.steric.cutoff = 0.4;

    source.spring.enable = true;
    source.spring.cutoff = 0.5;
    source.spring.scale = 0.6;

    source.hydrophobicity.enable = true;
    source.hydrophobicity.cutoff = 0.7;
    source.hydrophobicity.scale = 0.8;

    source.electrostatic.enable = true;
    source.electrostatic.cutoff = 0.9;
    source.electrostatic.scale = 1.8;
    source.electrostatic.dielectric = 1.1;

    source.ivector.enable = true;

    source.viscosity.enable = true;
    source.viscosity.value = 1.2;

    source.probe.enable = true;
    source.probe.enableelectrostatic = true;
    source.probe.enablesteric = true;
    source.probe.x = 1.3;
    source.probe.y = 1.4;
    source.probe.z = 1.5;
    source.probe.mass = 1.6;
    source.probe.epsilon = 1.7;
    source.probe.radius = 1.8;
    source.probe.charge = 1.9;

    // Assigns source to target.
    Configuration target;
    target = source;

    EXPECT_EQ(source.sim.nbsteps, target.sim.nbsteps);
    EXPECT_FLOAT_EQ(source.sim.timestep, target.sim.timestep);
    EXPECT_FLOAT_EQ(source.sim.samplerate, target.sim.samplerate);

    EXPECT_EQ(source.steric.enable, target.steric.enable);
    EXPECT_FLOAT_EQ(source.steric.gridscale, target.steric.gridscale);
    EXPECT_FLOAT_EQ(source.steric.cutoff, target.steric.cutoff);
    EXPECT_EQ(source.steric.mode, target.steric.mode);

    EXPECT_EQ(source.spring.enable, target.spring.enable);
    EXPECT_FLOAT_EQ(source.spring.cutoff, target.spring.cutoff);
    EXPECT_FLOAT_EQ(source.spring.scale, target.spring.scale);

    EXPECT_EQ(source.hydrophobicity.enable, target.hydrophobicity.enable);
    EXPECT_FLOAT_EQ(source.hydrophobicity.cutoff, target.hydrophobicity.cutoff);
    EXPECT_FLOAT_EQ(source.hydrophobicity.scale, target.hydrophobicity.scale);

    EXPECT_EQ(source.electrostatic.enable, target.electrostatic.enable);
    EXPECT_FLOAT_EQ(source.electrostatic.cutoff, target.electrostatic.cutoff);
    EXPECT_FLOAT_EQ(source.electrostatic.scale, target.electrostatic.scale);
    EXPECT_FLOAT_EQ(source.electrostatic.dielectric, target.electrostatic.dielectric);

    EXPECT_EQ(source.ivector.enable, target.ivector.enable);

    EXPECT_EQ(source.viscosity.enable, target.viscosity.enable);
    EXPECT_FLOAT_EQ(source.viscosity.value, target.viscosity.value);

    EXPECT_EQ(source.probe.enable, target.probe.enable);
    EXPECT_EQ(source.probe.enableelectrostatic, target.probe.enableelectrostatic);
    EXPECT_EQ(source.probe.enablesteric, target.probe.enablesteric);
    EXPECT_FLOAT_EQ(source.probe.x, target.probe.x);
    EXPECT_FLOAT_EQ(source.probe.y, target.probe.y);
    EXPECT_FLOAT_EQ(source.probe.z, target.probe.z);
    EXPECT_FLOAT_EQ(source.probe.mass, target.probe.mass);
    EXPECT_FLOAT_EQ(source.probe.epsilon, target.probe.epsilon);
    EXPECT_FLOAT_EQ(source.probe.radius, target.probe.radius);
}

// The Amber steric mode was renamed when its exponents were corrected, but
// .msp files still carry the old spelling. It must keep working AND must
// resolve to the Amber force field: SpringNetwork dispatches on this string
// and silently falls back to "linear" for anything unrecognised, so a mode
// that parses but does not map would run the wrong physics without a word.
TEST(Configuration, deprecated_amber_steric_mode_maps_to_the_current_name)
{
    Configuration config;
    config.steric.setFromString("mode", "lennard-jones-8-6Amber");
    EXPECT_EQ(std::string(config.steric.mode), "lennard-jones-12-6Amber");

    config.steric.setFromString("mode", "lennard-jones-12-6Amber");
    EXPECT_EQ(std::string(config.steric.mode), "lennard-jones-12-6Amber");

    config.steric.setFromString("mode", "linear");
    EXPECT_EQ(std::string(config.steric.mode), "linear");
}

// Registering a setting group is enough to make Configuration ACCEPT
// "group.name", but not to assign it: the value only lands if setFromString
// also has a branch for that group. Miss the branch and a valid-looking
// .msp line is swallowed in silence -- the setting stays at its default and
// nothing in the output says so. That is exactly what happened when
// dihedral.tangentialonly was added, so it is worth a test that goes through
// the real parse path rather than touching the field directly. That setting is
// gone with the ghost rings; the invariant is not, so the test now rides a
// family switch, which is the same shape. Note it builds Configuration
// directly: defaultConfiguration() sets these eight to true deliberately, so
// the false seen here is the raw constructor's, not what BioSpring runs with.
TEST(Configuration, dihedral_family_switch_survives_the_parse_path)
{
    Configuration config;
    EXPECT_FALSE(config.dihedralphi.enable);

    config.setFromString("dihedralphi.enable", "1");
    EXPECT_TRUE(config.dihedralphi.enable);

    config.setFromString("dihedralphi.enable", "0");
    EXPECT_FALSE(config.dihedralphi.enable);

    // A group that is registered but misspelled must still be refused.
    EXPECT_THROW(config.setFromString("dihedralphi.enabl", "1"), std::exception);
}


// A DUMPED CONFIGURATION MUST BE A READABLE ONE.
//
// biospring prints its whole configuration at startup, one `group.name = value`
// per line, and that dump is the record of what a run actually used. It could
// not be fed back: thirteen of the 113 parameters are paths or names that
// nobody set, so they print with nothing after the `=`, and the reader called
// that a syntax error -- impala.path, hbond.path, peptidebond.sites,
// densitygrid.path and nine more alike.
//
// The round trip here is dump, read, dump again, and compare the two dumps.
// Comparing them rather than the file to itself is what makes this a test of
// the VALUES surviving, not of the printer being deterministic.
TEST(Configuration, a_dumped_configuration_reads_back_unchanged)
{
    std::ostringstream first;
    defaultConfiguration().print(first);

    // The dump really does contain empty values, or this test is vacuous.
    unsigned empties = 0, parameters = 0;
    std::istringstream counting(first.str());
    for (std::string line; std::getline(counting, line);)
    {
        if (line.find(" = ") == std::string::npos && line.find(" =") == std::string::npos)
            continue;
        parameters++;
        if (line.size() >= 2 && line.compare(line.size() - 2, 2, "= ") == 0)
            empties++;
        else if (line.back() == '=')
            empties++;
    }
    EXPECT_GT(parameters, 100u);
    EXPECT_GT(empties, 0u) << "no parameter dumps an empty value, so this test proves nothing";

    const std::string path = biospring::tests::temp_path(".msp");
    {
        std::ofstream out(path);
        out << first.str();
    }

    auto reader = SafeConfigurationReader(path, defaultConfiguration());
    reader.setFileName(path);
    reader.read();

    std::ostringstream second;
    reader.getConfiguration().print(second);
    std::remove(path.c_str());

    EXPECT_EQ(first.str(), second.str());
}

// What an empty value MEANS, which is the reason the line-level refusal could
// not simply be deleted.
TEST(Configuration, an_empty_value_is_unset_for_a_path)
{
    Configuration config;

    // A string takes it: an empty path is how "no file" is spelled, and it is
    // what the dump writes for a path nobody set.
    config.setFromString("impala.path", "membrane.memb");
    EXPECT_EQ(config.imp.path, "membrane.memb");
    config.setFromString("impala.path", "");
    EXPECT_EQ(config.imp.path, "");

    // A number still assigns when it is one.
    config.setFromString("simulation.timestep", "2.5");
    EXPECT_DOUBLE_EQ(config.sim.timestep, 2.5);
}

// The other half: a number refuses the empty value BY NAME rather than keeping
// its default in silence.
//
// A death test, because logging::die calls exit(EXIT_FAILURE) -- it does not
// throw, so EXPECT_THROW would let the process leave and report nothing. The
// suite is named ...DeathTest so GoogleTest runs these first, as it asks.
TEST(ConfigurationDeathTest, a_number_refuses_what_is_not_one)
{
    // Empty: the case that made this necessary. Before, from_string's answer
    // was discarded at thirty-seven call sites and the default simply stayed.
    EXPECT_EXIT(
        {
            Configuration config;
            config.setFromString("simulation.timestep", "");
        },
        ::testing::ExitedWithCode(EXIT_FAILURE), "simulation.timestep.*expects a number");

    // And anything else that is not a number, which was silent for the same
    // reason and is the more likely typo.
    EXPECT_EXIT(
        {
            Configuration config;
            config.setFromString("simulation.timestep", "ten");
        },
        ::testing::ExitedWithCode(EXIT_FAILURE), "simulation.timestep.*expects a number");

    // A boolean already refused, and still does.
    EXPECT_EXIT(
        {
            Configuration config;
            config.setFromString("impala.enable", "");
        },
        ::testing::ExitedWithCode(EXIT_FAILURE), "cannot interpret boolean");
}

// -- Main function  ----------------------------------------------------------
int main(int argc, char * argv[])
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
