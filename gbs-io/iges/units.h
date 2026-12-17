#pragma once

/**
 * @file units.h
 * @brief Length unit of an IGES file (Global section, fields 14 and 15).
 *
 * Design: docs/sources/design/iges_reader.md, section 2.2.
 *
 * The units flag (field 14) gives the unit of the model space coordinates; flag 3 names it in
 * field 15. The model scale (field 13) is reported only: the coordinates are read in the unit of
 * the file, as most readers do.
 */

#include <gbs-io/iges/file.h>

#include <optional>
#include <string>
#include <string_view>

namespace gbs::iges
{
    /// Millimetres per unit of a unit name of the Global field 15 ("IN", "INCH", "MM", "FT", "MI", "M", "KM",
    /// "MIL", "UM", "CM", "UIN", with or without the leading "1H" removed by the parser); nullopt if unknown.
    [[nodiscard]] inline std::optional<double> unit_mm_of_name(std::string_view name)
    {
        std::string n;
        for (const char c : name)
            if (c != ' ')
                n += (c >= 'a' && c <= 'z') ? char(c - 'a' + 'A') : c;
        if (n == "IN" || n == "INCH" || n == "INCHES")
            return 25.4;
        if (n == "MM" || n == "MILLIMETER" || n == "MILLIMETRE")
            return 1.;
        if (n == "FT" || n == "FOOT" || n == "FEET")
            return 304.8;
        if (n == "MI" || n == "MILE")
            return 1609344.;
        if (n == "M" || n == "METER" || n == "METRE")
            return 1000.;
        if (n == "KM" || n == "KILOMETER" || n == "KILOMETRE")
            return 1e6;
        if (n == "MIL" || n == "MILS")
            return 0.0254;
        if (n == "UM" || n == "MICRON" || n == "MICRONS")
            return 1e-3;
        if (n == "CM" || n == "CENTIMETER" || n == "CENTIMETRE")
            return 10.;
        if (n == "UIN" || n == "MICROINCH")
            return 2.54e-5;
        return std::nullopt;
    }

    /// Millimetres per unit of a units flag (1 inch, 2 mm, 3 named by `name`, 4 foot, 5 mile, 6 metre,
    /// 7 kilometre, 8 mil, 9 micron, 10 centimetre, 11 microinch); nullopt if unknown.
    [[nodiscard]] inline std::optional<double> unit_mm_of_flag(int flag, std::string_view name = {})
    {
        switch (flag)
        {
        case 1: return 25.4;
        case 2: return 1.;
        case 3: return unit_mm_of_name(name);
        case 4: return 304.8;
        case 5: return 1609344.;
        case 6: return 1000.;
        case 7: return 1e6;
        case 8: return 0.0254;
        case 9: return 1e-3;
        case 10: return 10.;
        case 11: return 2.54e-5;
        default: return std::nullopt;
        }
    }

    /// Short name of the unit of a flag ("MM", "INCH", ...), or the name of field 15 for flag 3.
    [[nodiscard]] inline std::string unit_name_of_flag(int flag, std::string_view name = {})
    {
        constexpr const char *names[] = {"", "INCH", "MM", "", "FT", "MI", "M", "KM", "MIL", "UM", "CM", "UIN"};
        if (flag == 3 || flag < 1 || flag > 11)
            return std::string(name);
        return names[flag];
    }
} // namespace gbs::iges
