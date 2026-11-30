#pragma once
#include <stdexcept>
#include <array>
#include <format>
#include <string>

namespace gbs{
    template<typename T>
    class OutOfBoundsEval : public std::domain_error
    {
    public:
        explicit OutOfBoundsEval(T v, const std::array<T, 2> &bounds, const char *eval_msg ="Eval ") :
            std::domain_error{ std::format("{}{} out of bounds [ {} , {} ] error.", eval_msg, v, bounds[0], bounds[1]) } // (the shortest exact form: an excess of an ulp shows)
            { }

    };

    /**
     * @brief Error raised by the native BREP core (gbs-brep): invalid handle,
     * violated precondition of a builder, inconsistent topology.
     */
    class BRepError : public std::runtime_error
    {
    public:
        explicit BRepError(const std::string &msg) : std::runtime_error{"brep: " + msg} {}
    };
}
