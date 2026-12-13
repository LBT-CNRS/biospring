#ifndef __SETTING_H__
#define __SETTING_H__

#include <array>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "utils.hpp"

namespace biospring
{
namespace configuration
{

class ChoiceType
{
  public:
    std::string value;

    ChoiceType(const std::string value, const std::set<std::string> & valid) : value(value), _valid_choices(valid) {}

    ChoiceType & operator=(const std::string & v)
    {
        if (not _valid_choices.count(v))
            throw std::invalid_argument(utils::string::format("cannot assign value '%s': invalid choice", v.c_str()));
        value = v;
        return *this;
    }

    friend std::ostream & operator<<(std::ostream & os, const ChoiceType & choice)
    {
        os << choice.value;
        return os;
    }

    operator const std::string &() const { return value; }

    bool operator==(const ChoiceType & rhs) const { return value == rhs.value; }

  protected:
    std::set<std::string> _valid_choices;
};

struct _SettingFormatter
{
    std::string prefix;
    std::string separator;
    std::string assignment_operator;
    std::string eol;

    template <typename T> std::string format(const std::string & name, const T & value) const
    {
        std::stringstream ss;
        ss << prefix << separator << name << assignment_operator << value << eol;
        return ss.str();
    }

    template <typename T, size_t N> std::string format(const std::string & name, const std::array<T, N> & value) const
    {
        std::stringstream ss;
        ss << prefix << separator << name << assignment_operator;
        for (size_t i = 0; i < N - 1; ++i)
            ss << value[i] << " ";
        ss << value[N - 1] << eol;
        return ss.str();
    }

    template <typename T> void print(const std::string & name, const T & value, std::ostream & os = std::cout) const
    {
        os << format(name, value);
    }
};

class SettingBase
{
  public:
    std::string name;

    SettingBase() = delete;
    SettingBase(const std::string & name) : name(name), _parameterNames(), _mspFormatter({name, ".", " = ", "\n"}) {}

    virtual void setFromString(const std::string & param, const std::string & s) = 0;
    virtual void print(std::ostream & os = std::cout) const = 0;

    const std::vector<std::string> & getAllParameters() const { return _parameterNames; }

  protected:
    std::vector<std::string> _parameterNames;
    _SettingFormatter _mspFormatter;

    void _parse_bool(bool & b, const std::string & s, const std::string param)
    {
        bool success = utils::string::from_string<bool>(b, s);
        if (not success)
            logging::die("Configuration: %s.%s: cannot assign value '%s': cannot interpret boolean", name.c_str(),
                         param.c_str(), s.c_str());
    }

    // Every NUMERIC parameter goes through here, and the point is the check.
    //
    // from_string returns false when the text is not a number and leaves the
    // destination alone, and thirty-seven call sites used to DISCARD that
    // return: `simulation.timestep = ten` kept the default silently, and the
    // run that followed was not the run the file asked for. The empty value is
    // the case that forced the issue -- a configuration dump writes
    // `impala.path = ` for a path nobody set, so an empty value had to become
    // legal at the line level (see SafeConfigurationReader::_splitLine), and
    // legal-but-unchecked would have turned `simulation.timestep = ` from a
    // syntax error into a silent default. So the type decides: a string takes
    // the empty value as "unset", and a number refuses it BY NAME.
    template <typename T> void _parse_number(T & out, const std::string & s, const std::string & param)
    {
        if (not utils::string::from_string<T>(out, s))
            logging::die("Configuration: %s.%s: cannot assign value '%s': expects a number", name.c_str(),
                         param.c_str(), s.c_str());
    }
};

class EnergySetting : public SettingBase
{
  public:
    bool enable;
    double scale;
    double cutoff;

    EnergySetting(const std::string & name) : SettingBase(name), enable(false), scale(1.0), cutoff(0.0)
    {
        _parameterNames = {"enable", "scale", "cutoff"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "scale")
            _parse_number(scale, s, param);
        else if (param == "cutoff")
            _parse_number(cutoff, s, param);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("scale", scale, os);
        _mspFormatter.print("cutoff", cutoff, os);
    }
};

class ElectrostaticSetting : public EnergySetting
{
  public:
    double dielectric;

    // Make the dielectric grow with distance -- epsilon(r) = dielectric * r,
    // r in Angstrom (Warshel & Levitt 1976). A constant 78 screens a pair at
    // contact exactly as hard as one 30 A away, and that is wrong in the
    // direction that matters: no water fits between two atoms 3 A apart, so
    // the short-range interaction is barely screened in reality. Measured on
    // a native alpha-helix hydrogen bond of ubiquitin, the amide/carbonyl
    // attraction is -13.61 kJ/mol unscreened and -0.17 at 78.
    //
    // OFF by default: it changes every electrostatic energy in the model, so
    // it is a modelling choice and not a correction.
    bool distancedependent;

    ElectrostaticSetting(const std::string & name)
        : EnergySetting(name), dielectric(1.0), distancedependent(false)
    {
        _parameterNames = {"enable", "scale", "cutoff", "dielectric", "distancedependent"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "dielectric")
            _parse_number(dielectric, s, param);
        else if (param == "distancedependent")
            _parse_bool(distancedependent, s, param);
        else
            EnergySetting::setFromString(param, s);
    }

    void print(std::ostream & os = std::cout) const override
    {
        EnergySetting::print(os);
        _mspFormatter.print("dielectric", dielectric, os);
        _mspFormatter.print("distancedependent", distancedependent, os);
    }
};

// The pairwise hydrophobic term, which needs one parameter the other energies
// do not: the distance over which it decays.
//
// It sits here rather than being written into the law for the same reason
// `dielectric` does: it is a property of the solvent that the modeller picks,
// not a universal constant. The default, 10 A, is the decay length
// Israelachvili & Pashley measured between two MACROSCOPIC hydrophobic
// surfaces (Nature 300:341, 1982, published as 22 exp(-D/10) mJ.m-2 with D in
// A), which is where the law in hydrophobic_shared.h comes from. Later work
// puts the range anywhere between 3 and 10 A depending on the system, and two
// coarse-grained beads are not two macroscopic plates -- so 10 is the value
// the published law calls for, not a value validated between beads.
class HydrophobicitySetting : public EnergySetting
{
  public:
    double decaylength;

    HydrophobicitySetting(const std::string & name) : EnergySetting(name), decaylength(10.0)
    {
        _parameterNames = {"enable", "scale", "cutoff", "decaylength"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "decaylength")
            _parse_number(decaylength, s, param);
        else
            EnergySetting::setFromString(param, s);
    }

    void print(std::ostream & os = std::cout) const override
    {
        EnergySetting::print(os);
        _mspFormatter.print("decaylength", decaylength, os);
    }
};

class TrajectorySetting : public SettingBase
{
  public:
    bool enable;
    std::string path;
    size_t frequency;

    TrajectorySetting(const std::string & name) : SettingBase(name), enable(false), path(), frequency(100)
    {
        _parameterNames = {"enable", "path", "frequency"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "frequency")
            _parse_number(frequency, s, param);
        else if (param == "path")
            path = s;
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("path", path, os);
        _mspFormatter.print("frequency", frequency, os);
    }
};

class GridSetting : public SettingBase
{
  public:
    bool enable;
    std::string path;
    double scale;

    GridSetting(const std::string & name) : SettingBase(name), enable(false), path(), scale(1.0)
    {
        _parameterNames = {"enable", "path", "scale"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "scale")
            _parse_number(scale, s, param);
        else if (param == "path")
            path = s;
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("path", path, os);
        _mspFormatter.print("scale", scale, os);
    }
};

// The Langevin thermostat: a switch of its own, so it can be turned off
// without touching the temperature and on without having to remember that a
// temperature of zero means "off".
//
// Its FRICTION is viscosity.value -- not a second coefficient. Friction and
// the random kicks are one physical effect, the solvent this model does not
// simulate, and the fluctuation-dissipation relation fixes the size of one
// from the other. Enabling the thermostat with the viscosity off would ask for
// kicks from a solvent that does not drag, which is not a thermostat; setup()
// refuses it rather than running a model nobody asked for.
class ThermostatSetting : public SettingBase
{
  public:
    bool enable;
    double temperature;   // K

    ThermostatSetting(const std::string & name) : SettingBase(name), enable(false), temperature(300.0)
    {
        _parameterNames = {"enable", "temperature"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "temperature")
            _parse_number(temperature, s, param);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("temperature", temperature, os);
    }
};

// AMBER's 1-4 scale factors, scnb and scee, for the pairs three bonds apart.
//
// BioSpring excludes only SPRUNG pairs from the non-bonded terms and scales
// nothing, so its 1-4 pairs are live at full strength. AMBER's are not: it
// divides their Lennard-Jones by 2 and their Coulomb by 1.2, and its bonded
// parameters were fitted with those factors in place. Measured on 075's
// hairpin, the 293 1-4 pairs inside the nucleobases carry +578 kJ/mol of
// Lennard-Jones where AMBER charges +289 on the same pairs -- exactly the
// missing factor of two -- which opens every base ring by 14 pm and drags the
// glycosidic torsion 91 degrees off its start.
//
// Off by default, because turning it on changes the energy of every network
// already built. The 1-4 pairs are derived at setup from the spring mesh
// itself (see SpringNetwork::_buildOneFourPairs), so no .nc has to be rebuilt.
class Scale14Setting : public SettingBase
{
  public:
    bool enable;
    double steric;      // AMBER's 1/scnb
    double coulomb;     // AMBER's 1/scee

    Scale14Setting(const std::string & name)
        : SettingBase(name), enable(false), steric(0.5), coulomb(1.0 / 1.2)
    {
        _parameterNames = {"enable", "steric", "coulomb"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "steric")
            _parse_number(steric, s, param);
        else if (param == "coulomb")
            _parse_number(coulomb, s, param);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("steric", steric, os);
        _mspFormatter.print("coulomb", coulomb, os);
    }
};

class SimulationSetting : public SettingBase
{
  public:
    int nbsteps;
    double timestep;
    size_t samplerate;
    double neighborskin;

    // Width of a neighbour-search cell, in A. Zero asks for the automatic
    // choice, which is what every run should want; see
    // SpringNetwork::chooseCellWidth. It is NOT a cutoff, and making it one
    // is the pessimal setting rather than the neutral one.
    double cellsize;

    SimulationSetting(const std::string & name)
        : SettingBase(name), nbsteps(0), timestep(0.0), samplerate(1), neighborskin(-1.0), cellsize(0.0)
    {
        _parameterNames = {"nbsteps", "timestep", "samplerate", "neighborskin", "cellsize"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "nbsteps")
            _parse_number(nbsteps, s, param);
        else if (param == "timestep")
            _parse_number(timestep, s, param);
        else if (param == "samplerate")
            _parse_number(samplerate, s, param);
        else if (param == "neighborskin")
            _parse_number(neighborskin, s, param);
        else if (param == "cellsize")
            _parse_number(cellsize, s, param);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("nbsteps", nbsteps, os);
        _mspFormatter.print("timestep", timestep, os);
        _mspFormatter.print("samplerate", samplerate, os);
        _mspFormatter.print("neighborskin", neighborskin, os);
        _mspFormatter.print("cellsize", cellsize, os);
    }
};

class StericSetting : public SettingBase
{
  public:
    bool enable;
    double gridscale;
    double cutoff;
    ChoiceType mode;
    // How two radii combine. "default" means the law's own rule, which is the
    // rule of the parameter set that law was published with -- see
    // STERIC_RADIUS_RULE_* in forcefield/energy/steric.hpp. Set it explicitly
    // only when pairing a .ff with a law it did not come from, because the
    // `radius` column does not hold the same quantity in every file: amber*.ff
    // holds R* = rmin/2 and its radii SUM, while CAonlyLewitt.ff holds a CA-CA
    // contact distance and its radii must be MEANED. The full table is in
    // forcefield/shared/steric_shared.h. Zacharias' law ignores this: its
    // product on the radius is inseparable from its product on epsilon.
    ChoiceType radiusrule;

    StericSetting(const std::string & name)
        : SettingBase(name), enable(false), gridscale(1.0), cutoff(0.0),
          mode("linear", {"linear", "lennard-jones-8-6Lewitt", "lennard-jones-8-6Zacharias", "lennard-jones-12-6Amber"}),
          radiusrule("default", {"default", "sum", "geometric-mean", "arithmetic-mean"})
    {
        _parameterNames = {"enable", "gridscale", "cutoff", "mode", "radiusrule"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "gridscale")
            _parse_number(gridscale, s, param);
        else if (param == "cutoff")
            _parse_number(cutoff, s, param);
        else if (param == "mode")
            _parse_mode(s);
        else if (param == "radiusrule")
            radiusrule = s;
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("gridscale", gridscale, os);
        _mspFormatter.print("cutoff", cutoff, os);
        _mspFormatter.print("mode", mode, os);
        _mspFormatter.print("radiusrule", radiusrule, os);
    }

  protected:
    // Former spelling of lennard-jones-12-6Amber, still carried by .msp files
    // in the wild. Translated to the current name rather than merely added to
    // the choice set: SpringNetwork::_setupForceField dispatches on the
    // string and falls back to "linear" for anything it does not recognise,
    // without complaining, so accepting the old spelling without mapping it
    // would silently run a different force field than the file asks for.
    static constexpr const char * _DEPRECATED_AMBER_MODE = "lennard-jones-8-6Amber";
    static constexpr const char * _AMBER_MODE = "lennard-jones-12-6Amber";

    void _parse_mode(const std::string & value)
    {
        if (value == _DEPRECATED_AMBER_MODE)
        {
            logging::warning("Configuration: %s.mode: '%s' was renamed '%s'; using the latter. "
                             "Update the .msp -- the old name will stop being accepted.",
                             name.c_str(), _DEPRECATED_AMBER_MODE, _AMBER_MODE);
            mode = _AMBER_MODE;
            return;
        }
        try
        {
            mode = value;
        }
        catch (const std::invalid_argument &)
        {
            logging::die("Configuration: %s: cannot assign value '%s': invalid choice", name.c_str(), value.c_str());
        }
    }
};

class ImpalaSetting : public SettingBase
{
  public:
    bool enable;
    double scale;
    // A .memb file of analytic implicit membranes -- see
    // src/IO/MembraneReader.h for the format. Empty keeps the single flat
    // membrane at z = 0 that this term has always had, so every .msp written
    // before this key reads the same; biospring says so at startup rather
    // than leaving the geometry to be guessed from the term's name.
    std::string path;

    ImpalaSetting(const std::string & name) : SettingBase(name), enable(false), scale(1.0), path()
    {
        _parameterNames = {"enable", "scale", "path"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "scale")
            _parse_number(scale, s, param);
        else if (param == "path")
            path = s;
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("scale", scale, os);
        _mspFormatter.print("path", path, os);
    }
};

class ViscositySetting : public SettingBase
{
  public:
    bool enable;
    double value;

    ViscositySetting(const std::string & name) : SettingBase(name), enable(false), value(1.0)
    {
        _parameterNames = {"enable", "value"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "value")
            _parse_number(value, s, param);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("value", value, os);
    }
};

class InsertionVectorSetting : public SettingBase
{
  public:
    bool enable;
    std::array<size_t, 2> vector;

    InsertionVectorSetting(const std::string & name) : SettingBase(name), enable(false), vector({0, 0})
    {
        _parameterNames = {"enable", "vector"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "vector")
            _parseInsertionVector(s);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("vector", vector, os);
    }

  protected:
    void _parseInsertionVector(const std::string & s)
    {
        const std::vector<std::string> tokens = utils::string::split(s);

        if (tokens.size() != 2)
            logging::die("Configuration: %s: Invalid value for argument insertionvector: \"%s\" (expected: <particle1 "
                         "external id> <particle2 external id> ",
                         name.c_str(), s.c_str());

        if (not utils::string::from_string<size_t>(vector[0], tokens[0]))
            logging::die("Configuraton: %s: Cannot parse first particle id \"%s\"", name.c_str(), tokens[1].c_str());

        if (not utils::string::from_string<size_t>(vector[1], tokens[1]))
            logging::die("Configuraton: %s: Cannot parse second particle id \"%s\"", name.c_str(), tokens[1].c_str());
    }
};

class ProbeSetting : public SettingBase
{
  public:
    bool enable;
    bool enableelectrostatic;
    bool enablesteric;
    double x;
    double y;
    double z;
    double mass;
    double epsilon;
    double radius;
    double charge;

    ProbeSetting(const std::string & name)
        : SettingBase(name), enable(false), enableelectrostatic(false), enablesteric(false), x(0.0), y(0.0), z(0.0),
          mass(1.0), epsilon(1.0), radius(1.0), charge(0.0)
    {
        _parameterNames = {"enable", "enableelectrostatic", "enablesteric", "x", "y", "z", "mass", "epsilon", "radius",
                           "charge"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "enableelectrostatic")
            _parse_bool(enableelectrostatic, s, param);
        else if (param == "enablesteric")
            _parse_bool(enablesteric, s, param);
        else if (param == "x")
            _parse_number(x, s, param);
        else if (param == "y")
            _parse_number(y, s, param);
        else if (param == "z")
            _parse_number(z, s, param);
        else if (param == "mass")
            _parse_number(mass, s, param);
        else if (param == "epsilon")
            _parse_number(epsilon, s, param);
        else if (param == "radius")
            _parse_number(radius, s, param);
        else if (param == "charge")
            _parse_number(charge, s, param);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("enableelectrostatic", enableelectrostatic, os);
        _mspFormatter.print("enablesteric", enablesteric, os);
        _mspFormatter.print("x", x, os);
        _mspFormatter.print("y", y, os);
        _mspFormatter.print("z", z, os);
        _mspFormatter.print("mass", mass, os);
        _mspFormatter.print("epsilon", epsilon, os);
        _mspFormatter.print("radius", radius, os);
        _mspFormatter.print("charge", charge, os);
    }
};

class RigidBodySetting : public SettingBase
{
  public:
    bool enable, enablesampling, enablemontecarlo;
    double montecarlo_translation_norm;  // random translation to apply each step in Å
    double montecarlo_rotation_norm;     // random rotation to apply each step in °
    double montecarlo_temperature;

    RigidBodySetting(const std::string & name) : SettingBase(name), 
        enable(false), enablesampling(false), enablemontecarlo(false),
        montecarlo_translation_norm(0.1), montecarlo_rotation_norm(0.1),
        montecarlo_temperature(298.1)
    {
        _parameterNames = {"enable", "enablesampling", "enablemontecarlo",
            "montecarlo_translation_norm", "montecarlo_rotation_norm",
            "montecarlo_temperature"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "enablesampling")
            _parse_bool(enablesampling, s, param);
        else if (param == "enablemontecarlo")
            _parse_bool(enablemontecarlo, s, param);
        else if (param == "montecarlo_translation_norm")
            _parse_number(montecarlo_translation_norm, s, param);
        else if (param == "montecarlo_rotation_norm")
            _parse_number(montecarlo_rotation_norm, s, param);
        else if (param == "montecarlo_temperature")
            _parse_number(montecarlo_temperature, s, param);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("enablesampling", enablesampling, os);
        _mspFormatter.print("enablemontecarlo", enablemontecarlo, os);
        _mspFormatter.print("montecarlo_translation_norm", montecarlo_translation_norm, os);
        _mspFormatter.print("montecarlo_rotation_norm", montecarlo_rotation_norm, os);
        _mspFormatter.print("montecarlo_temperature", montecarlo_temperature, os);
    }
};

// Same enable/scale/cutoff triplet as EnergySetting, plus a `path` to the
// donor/acceptor table (see IO/DonorAcceptorRuleReader.h and
// data/reducerules/*.hbond) -- mirrors how GridSetting/TrajectorySetting
// carry their own input/output file path directly in the .msp file, rather
// than as a separate command-line-only option.
class HydrogenBondSetting : public EnergySetting
{
  public:
    std::string path;
    // Where to write the list of bonds actually held, one line each, at every
    // sample step. Empty (the default) writes nothing. A total energy and a
    // bond count cannot say WHICH bonds are held, and that is the only thing
    // that settles a disagreement about pairing: a fully extended chain
    // reports a perfectly healthy count made entirely of contacts between
    // neighbouring residues.
    std::string log;

    // The isostericity reduction, off by default. It multiplies the well by how
    // close the pair sits to the Watson-Crick geometry WITH RESPECT TO ITS OWN
    // BACKBONE -- the C1'-C1' distance and the two glycosidic angles -- which
    // is the one thing the donor-acceptor geometry provably cannot see: every
    // quantity the pairing term scores is preserved exactly when the partner is
    // turned 180 degrees about the bond axis. See
    // forcefield/shared/hbond_shared.h for the measurement, the parameter scan
    // and what the factor does and does not reproduce.
    //
    // Off by default because it is a reduction on an already-calibrated depth:
    // every existing .msp keeps the trajectory it had, to the bit.
    bool isostericity;
    // Whether the DISTANCE acceptance is a window or a floor.
    //
    // A window -- the original form -- is wrong for anything dynamic, and
    // measurably so: two bases on their way to pairing are FURTHER apart than
    // 10.46 A, so the Gaussian switches the well off exactly during the
    // approach. At a C1'-C1' of 12.5 A the factor is 0.157, at 14.5 A it is
    // 7e-4, and at the 18.6 A a free tRNA starts from it is zero. The term can
    // then only ever judge a pair that is already formed, and it cannot help
    // one form.
    //
    // A floor costs nothing and fixes it, because the parasites this term
    // exists to reject are SHORTER than a real pair, not longer: the +1
    // cross-strand diagonal measures 7.85 to 8.83 A against the native 10.5,
    // and the 180-degree mirror is caught by lambda (36.6 deg against 54.9),
    // not by distance. Measured on those populations:
    //
    //   form      native/parasite    approach kept
    //   window         7.3 x             5.3 %
    //   floor          7.0 x           100.0 %
    //
    // So the floor is the default and the window is kept only to reproduce the
    // measurements that were made with it.
    bool isostericitytwosided;
    // Whether a SPRING that pre-empts a bond this term would form is released,
    // handing the pair to the term.
    //
    // The assignment refuses any pair its two atoms are sprung by, because a
    // spring and a bond on one pair would count it twice. That leaves the
    // spring holding a pair the term exists to form and break -- and a spring
    // never breaks. A PDB's CONECT records declaring its hydrogen bonds produce
    // exactly this: on 073's ubiquitin, 47 declared backbone bonds, every one
    // of them welded shut.
    //
    // Releasing them was measured before this option existed, on a 70S
    // assembled with `mergespn --cutoff 7.0` and its 1780 cross-strand springs:
    // the spring energy moved from 40.03 to 40.07 kJ/mol -- they held nothing
    // mechanically -- while the real base pairs held went from 16 of 49 to 48
    // of 49. Mechanically invisible, functionally decisive.
    //
    // On by default, and it can only act where the term is enabled: an .msp
    // without the dynamic hydrogen bond keeps its trajectory to the bit. Set it
    // to 0 to keep a spring-held pair sprung, which is what every run before
    // this option did.
    bool releasesprings;
    // The Watson-Crick centres, measured on 8PKL over 1121 strict pairs:
    // 10.46 +/- 0.59 A and 54.9 +/- 5.6 degrees. The widths are NOT those
    // standard deviations -- they were scanned against the native, mirror and
    // non-canonical populations at once, and are wider, so that a real pair
    // keeps 84 % of its well while its mirror keeps 4.7 %.
    double isostericitydistance;
    double isostericitylambda;
    double isostericitydistancewidth;
    double isostericitylambdawidth;

    HydrogenBondSetting(const std::string & name)
        : EnergySetting(name), path(), log(), isostericity(false), isostericitytwosided(false), isostericitydistance(10.46),
          isostericitylambda(54.9), isostericitydistancewidth(1.5), isostericitylambdawidth(18.0),
          releasesprings(true)
    {
        _parameterNames = {"enable",        "scale",           "cutoff",
                           "path",          "log",             "isostericity",      "isostericitytwosided",
                           "isostericitydistance",             "isostericitylambda",
                           "isostericitydistancewidth",        "isostericitylambdawidth",
                           "releasesprings"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "path")
            path = s;
        else if (param == "log")
            log = s;
        else if (param == "isostericity")
            _parse_bool(isostericity, s, param);
        else if (param == "isostericitytwosided")
            _parse_bool(isostericitytwosided, s, param);
        else if (param == "isostericitydistance")
            _parse_number(isostericitydistance, s, param);
        else if (param == "isostericitylambda")
            _parse_number(isostericitylambda, s, param);
        else if (param == "isostericitydistancewidth")
            _parse_number(isostericitydistancewidth, s, param);
        else if (param == "isostericitylambdawidth")
            _parse_number(isostericitylambdawidth, s, param);
        else if (param == "releasesprings")
            _parse_bool(releasesprings, s, param);
        else
            EnergySetting::setFromString(param, s);
    }

    void print(std::ostream & os = std::cout) const override
    {
        EnergySetting::print(os);
        _mspFormatter.print("path", path, os);
        _mspFormatter.print("log", log, os);
        _mspFormatter.print("isostericity", isostericity, os);
        _mspFormatter.print("isostericitytwosided", isostericitytwosided, os);
        _mspFormatter.print("isostericitydistance", isostericitydistance, os);
        _mspFormatter.print("isostericitylambda", isostericitylambda, os);
        _mspFormatter.print("isostericitydistancewidth", isostericitydistancewidth, os);
        _mspFormatter.print("isostericitylambdawidth", isostericitylambdawidth, os);
        _mspFormatter.print("releasesprings", releasesprings, os);
    }
};

// The SECOND stage of making a covalent bond at run time: once two residues
// have been held in the attack conformation long enough, the spring topology is
// REWRITTEN so the new bond exists and cannot come undone.
//
// The first stage -- bringing the nucleophile onto the electrophile at the
// Burgi-Dunitz angle -- is the hydrogen bond term with an out-of-plane lobe
// site (see spn/ParticleProperty.h), and nothing here duplicates it. What this
// adds is the irreversible part, which no potential well can express: a bond
// that has formed is a different molecule, not a deeper minimum of the same one.
// A motor's power stroke: the equilibrium CONFORMATION moves and the network
// falls into it. See spn/PowerStroke.h for why this cannot be a bond that
// breaks -- every spring is built at its rest length, so breaking one releases
// exactly nothing.
class PowerStrokeSetting : public SettingBase
{
  public:
    bool enable;
    // The file, one line per spring: "<i> <j> <rest length in A>". Particle
    // indices, so it is written against ONE network, and the reader refuses it
    // against any other rather than moving the wrong spring.
    std::string path;
    // The iteration the first transition fires on.
    unsigned step;
    // How many steps between transitions, 0 for a single stroke. A motor
    // alternates between its two conformations, and each transition re-arms on
    // the geometry it finds.
    unsigned period;
    // Over how many steps the rest lengths travel. 0 moves them at once, which
    // is a step function on the force and shakes the network.
    unsigned ramp;
    // kJ.mol-1 the arming must put into the network. Every target is scaled
    // toward the current length until the sum of 1/2 k (r - r0)^2 equals it, so
    // "one ATP" is arithmetic and not an assertion. 0 takes the file as it is.
    double energy;

    PowerStrokeSetting(const std::string & name)
        : SettingBase(name), enable(false), path(), step(0), period(0), ramp(2000), energy(0.0)
    {
        _parameterNames = {"enable", "path", "step", "period", "ramp", "energy"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "path")
            path = s;
        else if (param == "step")
            utils::string::from_string<decltype(step)>(step, s);
        else if (param == "period")
            utils::string::from_string<decltype(period)>(period, s);
        else if (param == "ramp")
            utils::string::from_string<decltype(ramp)>(ramp, s);
        else if (param == "energy")
            utils::string::from_string<decltype(energy)>(energy, s);
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("path", path, os);
        _mspFormatter.print("step", step, os);
        _mspFormatter.print("period", period, os);
        _mspFormatter.print("ramp", ramp, os);
        _mspFormatter.print("energy", energy, os);
    }
};

class PeptideBondSetting : public SettingBase
{
  public:
    bool enable;
    // The .rbody the network was built from. The new springs are created by the
    // SAME rule that would have created them had the bond been there from the
    // start, so the product is the model's own peptide and not a special case.
    std::string path;
    // Which rule describes the new bond: the suffix after the residue code, so
    // "PSI" picks up A_PSI, R_PSI, ... -- {CA, C, O, +N, +H, +CA}, the peptide
    // plane ahead of a residue.
    std::string group;
    // Which PAIR inside that group is the bond being made, as
    // "<electrophile>:<nucleophile>". The rule itself cannot say: it is six
    // atoms sprung pairwise, with no distinguished pair among the fifteen.
    std::string bond;
    double stiffness; // kJ.mol-1.A-2, what the new springs get
    double distance;  // A, below which the nucleophile counts as attacking
    double weight;    // 0..1, the angular factor both ends must reach together
    unsigned dwell;   // consecutive steps the two conditions must hold
    // Over how many steps the new springs are drawn from the length they were
    // BORN at -- the attack distance, so no energy appears out of nothing -- to
    // the length an ideal trans peptide plane gives them. 0 leaves them where
    // they were born, which is a 2.9 A "peptide bond".
    unsigned ramp;
    // The names an atom may have to be the LEAVING GROUP, space-separated (e.g.
    // "OXT O3'"), and empty by default. It is looked for among the atoms BONDED
    // to the electrophile, wherever they live, and what breaks is every spring
    // between it and the electrophile's residue.
    //
    // That one rule covers both chemistries. A free acid's OXT is inside that
    // residue, so all its springs go and it departs whole -- the water that
    // leaves. An aminoacyl-tRNA's O3' belongs to the tRNA, so only the ester
    // C-O goes and the oxygen stays on its ribose: the peptide transfers to the
    // other tRNA and this one is left deacylated, which is peptidyl transfer.
    //
    // Breaking is both ways: a spring is also what keeps a pair out of the
    // steric and Coulomb terms, so what pushes the group away afterwards is
    // ordinary sterics.
    std::string leaving;
    // The .psite file that says WHERE a carbonyl carbon may be attacked from:
    // its antecedent and the plane that splits its two faces. Its own file and
    // its own reader on purpose -- a reactive site is not a hydrogen bond, and
    // filing it in the .hbond table meant either file could silently overwrite
    // the other's direction on an atom both named. Empty falls back to whatever
    // the .hbond table tagged, which is what every configuration written before
    // this setting existed relies on.
    std::string sites;
    // The .grp the network was REDUCED with, when it was. amber.grp renames
    // every atom per residue -- C becomes AC for alanine, RC for arginine --
    // so on a reduced network the names in `bond` and in the .rbody rules find
    // nothing without it. Same table, same purpose, as pdb2spn --rigidbody's
    // own naming translation.
    std::string naming;
    std::string log;

    PeptideBondSetting(const std::string & name)
        : SettingBase(name), enable(false), path(), group("PSI"), bond("C:N"), stiffness(650.0), distance(3.2),
          weight(0.5), dwell(200), ramp(2000), leaving(), sites(), naming(), log()
    {
        _parameterNames = {"enable",  "path",  "group",   "bond",   "stiffness", "distance",
                           "weight",  "dwell", "ramp",    "leaving", "sites",    "naming",
                           "log"};
    }

    void setFromString(const std::string & param, const std::string & s) override
    {
        if (param == "enable")
            _parse_bool(enable, s, param);
        else if (param == "path")
            path = s;
        else if (param == "group")
            group = s;
        else if (param == "bond")
            bond = s;
        else if (param == "stiffness")
            _parse_number(stiffness, s, param);
        else if (param == "distance")
            _parse_number(distance, s, param);
        else if (param == "weight")
            _parse_number(weight, s, param);
        else if (param == "dwell")
            _parse_number(dwell, s, param);
        else if (param == "ramp")
            _parse_number(ramp, s, param);
        else if (param == "leaving")
            leaving = s;
        else if (param == "sites")
            sites = s;
        else if (param == "naming")
            naming = s;
        else if (param == "log")
            log = s;
        else
            logging::die("%s: unknown parameter '%s'", name.c_str(), param.c_str());
    }

    void print(std::ostream & os = std::cout) const override
    {
        _mspFormatter.print("enable", enable, os);
        _mspFormatter.print("path", path, os);
        _mspFormatter.print("group", group, os);
        _mspFormatter.print("bond", bond, os);
        _mspFormatter.print("stiffness", stiffness, os);
        _mspFormatter.print("distance", distance, os);
        _mspFormatter.print("weight", weight, os);
        _mspFormatter.print("dwell", dwell, os);
        _mspFormatter.print("ramp", ramp, os);
        _mspFormatter.print("leaving", leaving, os);
        _mspFormatter.print("sites", sites, os);
        _mspFormatter.print("naming", naming, os);
        _mspFormatter.print("log", log, os);
    }
};

} // namespace configuration
} // namespace biospring

#endif // __SETTING_H__
