#include "IO/MembraneReader.h"

#include "forcefield/energy/imp.hpp"
#include "logging.h"
#include "utils/string.hpp"

#include <cstddef>

namespace biospring
{
namespace io
{

namespace
{
enum KeyIndex
{
    KEY_F = 0,
    KEY_Z0 = 1,
    KEY_ALPHA = 2,
    KEY_ALIP = 3,
    KEY_NEWTON = 4
};
}

void MembraneReader::_close_record(std::size_t line_id)
{
    if (!_open)
        return;
    if (!_has_surface)
        logging::die("MembraneReader: %s: line %d: membrane '%s' has no F. Its zero set is the mid-surface, so "
                     "there is no membrane without it.",
                     getFileName().c_str(), static_cast<int>(line_id), _current.name.c_str());
    for (std::size_t i = 0; i < _membranes.size(); i++)
        if (_membranes.at(i).name == _current.name)
            logging::die("MembraneReader: %s: line %d: a membrane named '%s' is already declared",
                         getFileName().c_str(), static_cast<int>(line_id), _current.name.c_str());
    _membranes.add(_current);
    _open = false;
    _has_surface = false;
    for (bool & s : _seen)
        s = false;
}

void MembraneReader::_parse_line(const std::string & line, std::size_t line_id)
{
    const std::vector<std::string> tokens = utils::string::split(line);

    if (!tokens.empty() && tokens[0] == "MEMBRANE")
    {
        if (tokens.size() != 2)
            logging::die("MembraneReader: %s: line %d: MEMBRANE takes exactly one name, found %d tokens",
                         getFileName().c_str(), static_cast<int>(line_id), static_cast<int>(tokens.size()) - 1);
        _close_record(line_id);
        _current = membrane::Membrane();
        _current.name = tokens[1];
        // The defaults are the SAME constants the flat membrane uses, taken
        // from forcefield/energy/imp.hpp rather than written again here.
        _current.halfthickness = membrane::Expression::constant(forcefield::Z0);
        _current.alpha = membrane::Expression::constant(forcefield::ALPHA);
        _current.alip = membrane::Expression::constant(forcefield::ALIP);
        _current.newton = 1;
        _open = true;
        return;
    }

    const std::size_t equals = line.find('=');
    if (equals == std::string::npos)
        logging::die("MembraneReader: %s: line %d: expected 'MEMBRANE <name>' or '<key> = <value>', found '%s'",
                     getFileName().c_str(), static_cast<int>(line_id), line.c_str());
    if (!_open)
        logging::die("MembraneReader: %s: line %d: '%s' comes before any MEMBRANE line", getFileName().c_str(),
                     static_cast<int>(line_id), line.c_str());

    const std::string key = utils::string::trim(line.substr(0, equals));
    const std::string value = utils::string::trim(line.substr(equals + 1));
    if (value.empty())
        logging::die("MembraneReader: %s: line %d: '%s' is given no value", getFileName().c_str(),
                     static_cast<int>(line_id), key.c_str());

    // "<file> line N, membrane 'x', <key>" -- the parser puts this in front of
    // any syntax error, because a formula is written by hand and an error that
    // does not say where is an error the author has to hunt for.
    char where[512];
    snprintf(where, sizeof(where), "%s line %d, membrane '%s', %s", getFileName().c_str(), static_cast<int>(line_id),
             _current.name.c_str(), key.c_str());

    int index = -1;
    if (key == "F") index = KEY_F;
    else if (key == "z0") index = KEY_Z0;
    else if (key == "alpha") index = KEY_ALPHA;
    else if (key == "alip") index = KEY_ALIP;
    else if (key == "newton") index = KEY_NEWTON;
    else
        logging::die("MembraneReader: %s: line %d: unknown key '%s'. The keys are F, z0, alpha, alip and newton.",
                     getFileName().c_str(), static_cast<int>(line_id), key.c_str());

    if (_seen[index])
        logging::die("MembraneReader: %s: line %d: membrane '%s' gives '%s' twice", getFileName().c_str(),
                     static_cast<int>(line_id), _current.name.c_str(), key.c_str());
    _seen[index] = true;

    switch (index)
    {
    case KEY_F:
        _current.surface = membrane::Expression::parse(value, where);
        _has_surface = true;
        break;
    case KEY_Z0: _current.halfthickness = membrane::Expression::parse(value, where); break;
    case KEY_ALPHA: _current.alpha = membrane::Expression::parse(value, where); break;
    case KEY_ALIP: _current.alip = membrane::Expression::parse(value, where); break;
    case KEY_NEWTON:
    {
        unsigned passes = 0;
        if (!utils::string::from_string(passes, value) || passes > 4)
            logging::die("MembraneReader: %s: line %d: newton takes a number of refinement passes from 0 to 4, "
                         "found '%s'",
                         getFileName().c_str(), static_cast<int>(line_id), value.c_str());
        _current.newton = passes;
        break;
    }
    default: break;
    }
}

void MembraneReader::read()
{
    safeOpen();

    std::string buffer;
    std::size_t line_id = 0;
    while (_instream)
    {
        line_id++;
        std::getline(_instream, buffer);
        // A '#' anywhere starts a comment, not just at the start of a line:
        // a formula earns an explanation on its own line.
        const std::size_t hash = buffer.find('#');
        if (hash != std::string::npos)
            buffer = buffer.substr(0, hash);
        buffer = utils::string::trim(buffer);
        if (!buffer.empty())
            _parse_line(buffer, line_id);
    }
    _close_record(line_id);
    close();

    if (_membranes.empty())
        logging::die("MembraneReader: %s: the file declares no membrane. Remove impala.path to get the flat "
                     "membrane, rather than asking for a file that holds nothing.",
                     getFileName().c_str());
}

} // namespace io
} // namespace biospring
