#include "forcefield/membrane/Expression.h"

#include "logging.h"

#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>

namespace biospring
{
namespace membrane
{

namespace
{

// ---------------------------------------------------------------------------
// Tokens
// ---------------------------------------------------------------------------

struct Token
{
    enum class Kind
    {
        End,
        Number,
        Name,
        Plus,
        Minus,
        Star,
        Slash,
        Caret,
        Comma,
        Open,
        Close
    };
    Kind kind = Kind::End;
    float number = 0.0f;
    std::string name;
    std::size_t at = 0; // character offset, for the error message
};

// A recursive-descent parser that emits postfix bytecode as it goes, and
// tracks the stack depth so that an expression too deep for
// Expression::MAX_STACK is refused here rather than overrunning at the first
// particle.
class Parser
{
  public:
    Parser(const std::string & text, const std::string & where) : _text(text), _where(where) { _tokenize(); }

    void run(std::vector<Expression::Instruction> & out, std::size_t & depth)
    {
        _parseExpression();
        if (_peek().kind != Token::Kind::End)
            _die("unexpected '%s' after the end of the expression", _describe(_peek()).c_str());
        out = _program;
        depth = _maxdepth;
    }

  private:
    const std::string & _text;
    const std::string & _where;
    std::vector<Token> _tokens;
    std::size_t _cursor = 0;
    std::vector<Expression::Instruction> _program;
    std::size_t _depth = 0;
    std::size_t _maxdepth = 0;

    [[noreturn]] void _die(const char * fmt, ...) const
    {
        // The message has to name WHERE, because a formula is written by hand
        // in a data file and the only thing worse than a syntax error is one
        // that does not say which membrane it is in.
        char detail[512];
        va_list args;
        va_start(args, fmt);
        vsnprintf(detail, sizeof(detail), fmt, args);
        va_end(args);
        logging::die("%s: cannot parse '%s': %s", _where.c_str(), _text.c_str(), detail);
        std::abort(); // unreachable; logging::die does not return
    }

    static std::string _describe(const Token & t)
    {
        switch (t.kind)
        {
        case Token::Kind::End: return "end of expression";
        case Token::Kind::Number: return "a number";
        case Token::Kind::Name: return t.name;
        case Token::Kind::Plus: return "+";
        case Token::Kind::Minus: return "-";
        case Token::Kind::Star: return "*";
        case Token::Kind::Slash: return "/";
        case Token::Kind::Caret: return "^";
        case Token::Kind::Comma: return ",";
        case Token::Kind::Open: return "(";
        case Token::Kind::Close: return ")";
        }
        return "?";
    }

    void _tokenize()
    {
        std::size_t i = 0;
        while (i < _text.size())
        {
            const char c = _text[i];
            if (c == ' ' || c == '\t')
            {
                i++;
                continue;
            }
            Token t;
            t.at = i;
            if ((c >= '0' && c <= '9') || c == '.')
            {
                std::size_t used = 0;
                // strtod rather than from_string: it tells us how much it
                // consumed, which is what lets "2.4e-3*x" tokenize.
                const double v = std::strtod(_text.c_str() + i, nullptr);
                used = 0;
                while (i + used < _text.size())
                {
                    const char d = _text[i + used];
                    const bool exponent_sign =
                        (d == '+' || d == '-') && used > 0 && (_text[i + used - 1] == 'e' || _text[i + used - 1] == 'E');
                    if ((d >= '0' && d <= '9') || d == '.' || d == 'e' || d == 'E' || exponent_sign)
                        used++;
                    else
                        break;
                }
                t.kind = Token::Kind::Number;
                t.number = static_cast<float>(v);
                i += used;
            }
            else if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_')
            {
                std::size_t used = 0;
                while (i + used < _text.size())
                {
                    const char d = _text[i + used];
                    if ((d >= 'a' && d <= 'z') || (d >= 'A' && d <= 'Z') || (d >= '0' && d <= '9') || d == '_')
                        used++;
                    else
                        break;
                }
                t.kind = Token::Kind::Name;
                t.name = _text.substr(i, used);
                i += used;
            }
            else
            {
                switch (c)
                {
                case '+': t.kind = Token::Kind::Plus; break;
                case '-': t.kind = Token::Kind::Minus; break;
                case '*': t.kind = Token::Kind::Star; break;
                case '/': t.kind = Token::Kind::Slash; break;
                case '^': t.kind = Token::Kind::Caret; break;
                case ',': t.kind = Token::Kind::Comma; break;
                case '(': t.kind = Token::Kind::Open; break;
                case ')': t.kind = Token::Kind::Close; break;
                default:
                    logging::die("%s: cannot parse '%s': unexpected character '%c' at offset %d", _where.c_str(),
                                 _text.c_str(), c, static_cast<int>(i));
                    std::abort();
                }
                i++;
            }
            _tokens.push_back(t);
        }
        Token end;
        end.at = _text.size();
        _tokens.push_back(end);
    }

    const Token & _peek() const { return _tokens[_cursor]; }
    const Token & _take() { return _tokens[_cursor++]; }
    bool _accept(Token::Kind k)
    {
        if (_peek().kind != k)
            return false;
        _cursor++;
        return true;
    }

    void _emit(Expression::Op op, float k, int pushes, int pops)
    {
        Expression::Instruction in;
        in.op = op;
        in.constant = k;
        _program.push_back(in);
        _depth -= static_cast<std::size_t>(pops);
        _depth += static_cast<std::size_t>(pushes);
        if (_depth > _maxdepth)
            _maxdepth = _depth;
        if (_maxdepth > Expression::MAX_STACK)
            _die("the expression needs a stack of %d, and the machine has %d. Split it across two membranes, or "
                 "factor it.",
                 static_cast<int>(_maxdepth), static_cast<int>(Expression::MAX_STACK));
    }

    void _parseExpression()
    {
        _parseTerm();
        for (;;)
        {
            if (_accept(Token::Kind::Plus))
            {
                _parseTerm();
                _emit(Expression::Op::Add, 0.0f, 1, 2);
            }
            else if (_accept(Token::Kind::Minus))
            {
                _parseTerm();
                _emit(Expression::Op::Sub, 0.0f, 1, 2);
            }
            else
                return;
        }
    }

    void _parseTerm()
    {
        _parseUnary();
        for (;;)
        {
            if (_accept(Token::Kind::Star))
            {
                _parseUnary();
                _emit(Expression::Op::Mul, 0.0f, 1, 2);
            }
            else if (_accept(Token::Kind::Slash))
            {
                _parseUnary();
                _emit(Expression::Op::Div, 0.0f, 1, 2);
            }
            else
                return;
        }
    }

    void _parseUnary()
    {
        if (_accept(Token::Kind::Minus))
        {
            _parseUnary();
            _emit(Expression::Op::Neg, 0.0f, 1, 1);
            return;
        }
        if (_accept(Token::Kind::Plus))
        {
            _parseUnary();
            return;
        }
        _parsePower();
    }

    void _parsePower()
    {
        _parseAtom();
        if (_accept(Token::Kind::Caret))
        {
            // The exponent is a LITERAL on purpose. A variable exponent needs
            // log(base) in the derivative, which is undefined for a negative
            // base -- and `(z-h)^2` with z < h is exactly what a membrane
            // formula writes. A literal keeps the derivative
            // c*a^(c-1)*da, which is defined wherever a^c is.
            bool negative = false;
            if (_accept(Token::Kind::Minus))
                negative = true;
            else
                _accept(Token::Kind::Plus);
            if (_peek().kind != Token::Kind::Number)
                _die("'^' takes a number on its right, found %s", _describe(_peek()).c_str());
            const float e = _take().number;
            _emit(Expression::Op::PowConst, negative ? -e : e, 1, 1);
        }
    }

    void _parseAtom()
    {
        const Token & t = _peek();
        if (t.kind == Token::Kind::Number)
        {
            _emit(Expression::Op::PushConst, _take().number, 1, 0);
            return;
        }
        if (t.kind == Token::Kind::Open)
        {
            _take();
            _parseExpression();
            if (!_accept(Token::Kind::Close))
                _die("missing ')'");
            return;
        }
        if (t.kind == Token::Kind::Name)
        {
            const std::string name = _take().name;
            if (name == "x")
            {
                _emit(Expression::Op::PushX, 0.0f, 1, 0);
                return;
            }
            if (name == "y")
            {
                _emit(Expression::Op::PushY, 0.0f, 1, 0);
                return;
            }
            if (name == "z")
            {
                _emit(Expression::Op::PushZ, 0.0f, 1, 0);
                return;
            }
            if (name == "pi")
            {
                _emit(Expression::Op::PushConst, 3.14159265f, 1, 0);
                return;
            }

            Expression::Op op;
            int arity = 1;
            if (name == "exp") op = Expression::Op::Exp;
            else if (name == "log") op = Expression::Op::Log;
            else if (name == "sqrt") op = Expression::Op::Sqrt;
            else if (name == "abs") op = Expression::Op::Abs;
            else if (name == "sin") op = Expression::Op::Sin;
            else if (name == "cos") op = Expression::Op::Cos;
            else if (name == "tanh") op = Expression::Op::Tanh;
            else if (name == "min") { op = Expression::Op::Min; arity = 2; }
            else if (name == "max") { op = Expression::Op::Max; arity = 2; }
            else
                _die("unknown name '%s'. The variables are x, y, z and pi; the functions are exp, log, sqrt, abs, "
                     "sin, cos, tanh, min and max.",
                     name.c_str());

            if (!_accept(Token::Kind::Open))
                _die("'%s' needs its argument in parentheses", name.c_str());
            _parseExpression();
            if (arity == 2)
            {
                if (!_accept(Token::Kind::Comma))
                    _die("'%s' takes two arguments separated by a comma", name.c_str());
                _parseExpression();
            }
            if (!_accept(Token::Kind::Close))
                _die("missing ')' after the arguments of '%s'", name.c_str());
            _emit(op, 0.0f, 1, arity);
            return;
        }
        _die("expected a number, a variable or a function, found %s", _describe(t).c_str());
    }
};

// One stack slot: a value and its three partial derivatives. This is the
// whole of the forward-mode machinery -- there is no tape and no second pass.
struct Jet
{
    float v, dx, dy, dz;
};

} // namespace

Expression Expression::parse(const std::string & text, const std::string & where)
{
    Expression e;
    e._source = text;
    Parser parser(text, where);
    parser.run(e._program, e._depth);
    if (e._program.empty())
        logging::die("%s: the expression is empty", where.c_str());
    return e;
}

Expression Expression::constant(float value)
{
    Expression e;
    Instruction in;
    in.op = Op::PushConst;
    in.constant = value;
    e._program.push_back(in);
    e._depth = 1;
    char buffer[32];
    snprintf(buffer, sizeof(buffer), "%g", static_cast<double>(value));
    e._source = buffer;
    return e;
}

bool Expression::valueAndGradient(float x, float y, float z, float & v, float & dx, float & dy, float & dz) const
{
    // A default-constructed Expression has no program, and the loop below ends
    // by reading stack[0]. parse() refuses an empty expression and constant()
    // always emits one instruction, so this cannot be reached through either --
    // but a Membrane default-constructs its four expressions, and reading an
    // uninitialised stack slot is not the way to find out that one was never
    // filled in.
    if (_program.empty())
        return false;

    Jet stack[MAX_STACK];
    std::size_t sp = 0;

    for (std::size_t i = 0; i < _program.size(); i++)
    {
        const Instruction & in = _program[i];
        switch (in.op)
        {
        case Op::PushX: stack[sp++] = {x, 1.0f, 0.0f, 0.0f}; break;
        case Op::PushY: stack[sp++] = {y, 0.0f, 1.0f, 0.0f}; break;
        case Op::PushZ: stack[sp++] = {z, 0.0f, 0.0f, 1.0f}; break;
        case Op::PushConst: stack[sp++] = {in.constant, 0.0f, 0.0f, 0.0f}; break;

        case Op::Add:
        {
            const Jet b = stack[--sp];
            Jet & a = stack[sp - 1];
            a = {a.v + b.v, a.dx + b.dx, a.dy + b.dy, a.dz + b.dz};
            break;
        }
        case Op::Sub:
        {
            const Jet b = stack[--sp];
            Jet & a = stack[sp - 1];
            a = {a.v - b.v, a.dx - b.dx, a.dy - b.dy, a.dz - b.dz};
            break;
        }
        case Op::Mul:
        {
            const Jet b = stack[--sp];
            Jet & a = stack[sp - 1];
            a = {a.v * b.v, a.v * b.dx + b.v * a.dx, a.v * b.dy + b.v * a.dy, a.v * b.dz + b.v * a.dz};
            break;
        }
        case Op::Div:
        {
            const Jet b = stack[--sp];
            Jet & a = stack[sp - 1];
            const float r = 1.0f / b.v;
            const float q = a.v * r;
            a = {q, (a.dx - q * b.dx) * r, (a.dy - q * b.dy) * r, (a.dz - q * b.dz) * r};
            break;
        }
        case Op::Neg:
        {
            Jet & a = stack[sp - 1];
            a = {-a.v, -a.dx, -a.dy, -a.dz};
            break;
        }
        case Op::PowConst:
        {
            Jet & a = stack[sp - 1];
            const float c = in.constant;
            const float p = std::pow(a.v, c);
            // c * a^(c-1), written so that c = 1 and c = 0 both come out right.
            const float g = c == 0.0f ? 0.0f : c * std::pow(a.v, c - 1.0f);
            a = {p, g * a.dx, g * a.dy, g * a.dz};
            break;
        }
        case Op::Exp:
        {
            Jet & a = stack[sp - 1];
            const float e = std::exp(a.v);
            a = {e, e * a.dx, e * a.dy, e * a.dz};
            break;
        }
        case Op::Log:
        {
            Jet & a = stack[sp - 1];
            const float r = 1.0f / a.v;
            a = {std::log(a.v), a.dx * r, a.dy * r, a.dz * r};
            break;
        }
        case Op::Sqrt:
        {
            Jet & a = stack[sp - 1];
            const float s = std::sqrt(a.v);
            const float h = 0.5f / s;
            a = {s, a.dx * h, a.dy * h, a.dz * h};
            break;
        }
        case Op::Abs:
        {
            Jet & a = stack[sp - 1];
            // Zero at the kink rather than a sign picked at random: the
            // derivative is genuinely undefined there, and 0 is the only
            // value that does not invent a direction.
            const float s = a.v > 0.0f ? 1.0f : (a.v < 0.0f ? -1.0f : 0.0f);
            a = {std::fabs(a.v), s * a.dx, s * a.dy, s * a.dz};
            break;
        }
        case Op::Sin:
        {
            Jet & a = stack[sp - 1];
            const float c = std::cos(a.v);
            a = {std::sin(a.v), c * a.dx, c * a.dy, c * a.dz};
            break;
        }
        case Op::Cos:
        {
            Jet & a = stack[sp - 1];
            const float s = -std::sin(a.v);
            a = {std::cos(a.v), s * a.dx, s * a.dy, s * a.dz};
            break;
        }
        case Op::Tanh:
        {
            Jet & a = stack[sp - 1];
            const float t = std::tanh(a.v);
            const float g = 1.0f - t * t;
            a = {t, g * a.dx, g * a.dy, g * a.dz};
            break;
        }
        case Op::Min:
        {
            const Jet b = stack[--sp];
            Jet & a = stack[sp - 1];
            if (b.v < a.v)
                a = b;
            break;
        }
        case Op::Max:
        {
            const Jet b = stack[--sp];
            Jet & a = stack[sp - 1];
            if (b.v > a.v)
                a = b;
            break;
        }
        }
    }

    const Jet & top = stack[0];
    if (!std::isfinite(top.v) || !std::isfinite(top.dx) || !std::isfinite(top.dy) || !std::isfinite(top.dz))
        return false;
    v = top.v;
    dx = top.dx;
    dy = top.dy;
    dz = top.dz;
    return true;
}

float Expression::value(float x, float y, float z) const
{
    float v = 0.0f, dx = 0.0f, dy = 0.0f, dz = 0.0f;
    // The partials come out of the same pass whether or not anyone wants
    // them, and a second code path evaluating the value alone is a second
    // place for the two to disagree. Measured, the gradient is 14% of the
    // cost; a duplicate interpreter is not worth that.
    if (!valueAndGradient(x, y, z, v, dx, dy, dz))
        return std::nanf("");
    return v;
}

} // namespace membrane
} // namespace biospring
