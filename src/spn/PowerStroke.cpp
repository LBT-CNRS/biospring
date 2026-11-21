#include "spn/PowerStroke.h"

#include <cmath>
#include <fstream>
#include <sstream>

#include "logging.h"
#include "spn/SpringNetwork.h"

namespace biospring
{
namespace spn
{

void PowerStroke::setup(SpringNetwork & network, const configuration::PowerStrokeSetting & settings)
{
    _enabled = false;
    _settings = settings;
    if (!settings.enable)
        return;
    if (settings.path.empty())
    {
        logging::error("power stroke: enabled but powerstroke.path names no file");
        return;
    }
    if (!_read(network, settings.path))
        return;
    _enabled = true;
    logging::status("Power stroke: %zu spring(s) from %s, first at step %u, period %u, ramp %u.",
                    _spring.size(), settings.path.c_str(), settings.step, settings.period, settings.ramp);
}

bool PowerStroke::_read(const SpringNetwork & network, const std::string & path)
{
    std::ifstream in(path);
    if (!in)
    {
        logging::error("power stroke: cannot read %s", path.c_str());
        return false;
    }
    // Which spring joins a pair: built once, because a file of a few hundred
    // lines against a million springs must not be a quadratic scan.
    std::map<unsigned long long, unsigned> bypair;
    const unsigned ns = network.getNumberOfSprings();
    for (unsigned s = 0; s < ns; ++s)
    {
        const unsigned a = network.getSpring(s).getParticle1().getId();
        const unsigned b = network.getSpring(s).getParticle2().getId();
        const unsigned lo = a < b ? a : b;
        const unsigned hi = a < b ? b : a;
        bypair[(static_cast<unsigned long long>(lo) << 32) | hi] = s;
    }
    std::string line;
    unsigned no = 0;
    while (std::getline(in, line))
    {
        ++no;
        const size_t h = line.find('#');
        if (h != std::string::npos)
            line.erase(h);
        std::istringstream ss(line);
        long i = -1, j = -1;
        double r0 = -1.0;
        if (!(ss >> i >> j >> r0))
            continue;
        if (i < 0 || j < 0 || static_cast<unsigned>(i) >= network.getNumberOfParticles() ||
            static_cast<unsigned>(j) >= network.getNumberOfParticles())
        {
            logging::error("power stroke: %s line %u names particle %ld-%ld, "
                           "outside the %u of this network",
                           path.c_str(), no, i, j, network.getNumberOfParticles());
            return false;
        }
        const unsigned lo = static_cast<unsigned>(i < j ? i : j);
        const unsigned hi = static_cast<unsigned>(i < j ? j : i);
        auto it = bypair.find((static_cast<unsigned long long>(lo) << 32) | hi);
        if (it == bypair.end())
        {
            logging::error("power stroke: %s line %u asks for the spring between "
                           "%ld and %ld, and this network has none -- the file was "
                           "written against another one",
                           path.c_str(), no, i, j);
            return false;
        }
        _spring.push_back(it->second);
        _rest.push_back(network.getSpring(it->second).getEquilibrium());
        _target.push_back(static_cast<float>(r0));
    }
    if (_spring.empty())
    {
        logging::error("power stroke: %s names no spring", path.c_str());
        return false;
    }
    _born.assign(_spring.size(), 0.0f);
    _aim.assign(_spring.size(), 0.0f);
    return true;
}

void PowerStroke::_arm(SpringNetwork & network, unsigned iteration, bool forward)
{
    // The energy the stroke is about to put in, with the springs where they
    // ACTUALLY are -- not where the last stroke left them. A motor re-arms on
    // the conformation it finds.
    double raw = 0.0;
    for (size_t k = 0; k < _spring.size(); ++k)
    {
        const Spring & s = network.getSpring(_spring[k]);
        const float aim = forward ? _target[k] : _rest[k];
        const double d = static_cast<double>(s.getLength()) - static_cast<double>(aim);
        raw += 0.5 * static_cast<double>(s.getStiffness()) * d * d;
    }
    // Scaling the targets toward the current lengths scales the energy as the
    // SQUARE, so the factor is a square root. With powerstroke.energy left at
    // 0 the file is taken as it is.
    double lambda = 1.0;
    if (_settings.energy > 0.0 && raw > 1e-12)
        lambda = std::sqrt(_settings.energy / raw);
    _armed = (lambda * lambda) * raw;
    for (size_t k = 0; k < _spring.size(); ++k)
    {
        Spring & s = network.getSpring(_spring[k]);
        const float aim = forward ? _target[k] : _rest[k];
        _born[k] = s.getEquilibrium();
        _aim[k] = static_cast<float>(s.getLength() + lambda * (aim - s.getLength()));
        if (_settings.ramp == 0)
            s.setEquilibrium(_aim[k]);
    }
    _laststep = iteration;
    ++_fired;
    logging::status("Power stroke %u at step %u, %s: %.2f kJ.mol-1 armed over %zu spring(s)%s.", _fired,
                    iteration, forward ? "stroke" : "recovery", _armed, _spring.size(),
                    _settings.energy > 0.0 ? ", scaled to powerstroke.energy" : "");
}

double PowerStroke::getRemainingEnergy(const SpringNetwork & network) const
{
    double e = 0.0;
    for (size_t k = 0; k < _spring.size(); ++k)
    {
        const Spring & s = network.getSpring(_spring[k]);
        const double d = static_cast<double>(s.getLength()) - static_cast<double>(_aim[k]);
        e += 0.5 * static_cast<double>(s.getStiffness()) * d * d;
    }
    return e;
}

bool PowerStroke::isRamping(unsigned iteration) const
{
    if (!_enabled || _settings.ramp == 0 || _fired == 0)
        return false;
    return iteration > _laststep && iteration <= _laststep + _settings.ramp;
}

bool PowerStroke::update(SpringNetwork & network, unsigned iteration)
{
    if (!_enabled)
        return false;
    bool fired = false;
    const bool first = (_fired == 0 && iteration == _settings.step);
    const bool again = (_fired > 0 && _settings.period > 0 && iteration >= _laststep + _settings.period);
    if (first || again)
    {
        _arm(network, iteration, _forward);
        _forward = !_forward;
        fired = true;
    }
    if (_settings.ramp > 0 && _fired > 0 && iteration > _laststep && iteration <= _laststep + _settings.ramp)
    {
        const float t = static_cast<float>(iteration - _laststep) / static_cast<float>(_settings.ramp);
        for (size_t k = 0; k < _spring.size(); ++k)
            network.getSpring(_spring[k]).setEquilibrium(_born[k] + t * (_aim[k] - _born[k]));
    }
    return fired;
}

} // namespace spn
} // namespace biospring
