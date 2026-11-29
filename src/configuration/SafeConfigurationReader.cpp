
#include "SafeConfigurationReader.hpp"
#include "../logging.h"
#include "../utils/string.hpp"

namespace biospring
{
namespace configuration
{

void SafeConfigurationReader::read()
{
    // Opens file for reading, dies if error occurs.
    safeOpen();

    // Actual reading.
    std::string buffer;
    for (size_t lineid = 1; std::getline(_instream, buffer); lineid++)
    {
        utils::string::trim(buffer);

        if (_isDataLine(buffer))
        {
            auto param = _splitLine(buffer, lineid);

            if (not _config.exists(param.name))
            {
                logging::die("SafeConfigurationReader: line %d: invalid parameter \"%s\"", lineid, param.name.c_str());
            }

            if (_isDuplicateParameter(param.name))
            {
                logging::die("SafeConfigurationReader: line %d: duplicate parameter error: \"%s\" has been found "
                             "multiple times in the parameter file",
                             lineid, param.name.c_str());
            }

            _registerParameter(param);
        }
    }
    close();
}

void SafeConfigurationReader::_registerParameter(const _Token & param)
{
    // Stores in internal list of initialized parameters for duplicate parameter detection.
    _initializedParameters.insert(param.name);

    // Sets configuration.
    _config.setFromString(param.name, param.value);
}

SafeConfigurationReader::_Token SafeConfigurationReader::_splitLine(const std::string & line, const size_t lineid)
{
    size_t loc = line.find("=");
    if (loc == std::string::npos)
    {
        logging::die("SafeConfigurationReader: line %d: syntax error: expects param = value (found \"%s\")", lineid,
                     line.c_str());
    }

    _Token tok;
    tok.name = utils::string::trim(line.substr(0, loc));
    tok.value = utils::string::trim(line.substr(loc + 1, line.size()));

    // An EMPTY VALUE IS LEGAL, and this is the only place that ever said
    // otherwise. Configuration::print writes one line per parameter, which for
    // a path nobody set is `impala.path = ` with nothing after it -- so the
    // dump of a default configuration could not be read back by the reader
    // that wrote it. Confirmed on impala.path, electrostaticgrid.path,
    // hbond.path and densitygrid.path alike: the key is not the point, the
    // empty value is.
    //
    // What the empty value MEANS is the type's business, not the line's: a
    // string parameter takes it as "unset", and SettingBase::_parse_number
    // refuses it by name for anything numeric. Rejecting it here refused both.
    //
    // A missing NAME is still a syntax error, and so is a line with no `=`:
    // neither names a parameter at all.
    if (tok.name.empty())
    {
        logging::die("SafeConfigurationReader: line %d: syntax error: expects param = value (found \"%s\")", lineid,
                     line.c_str());
    }

    return tok;
}

} // namespace configuration
} // namespace biospring
