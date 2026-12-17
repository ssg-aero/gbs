#include <doctest_gtest.hpp>
#include <gbs-io/iges/file.h>
#include <gbs-io/iges/units.h>

#include "tests_iges_helpers.h"

#include <clocale>
#include <cmath>
#include <ranges>
#include <string>

using namespace gbs::iges;
using iges_tests::Ent;
using iges_tests::make_iges;

namespace
{
    IgesFile parse_ok(const std::string &text)
    {
        auto f = parse_iges(text);
        if (!f)
            FAIL("parse error: " << to_string(f.error()));
        return std::move(*f);
    }

    bool has_warning(const IgesFile &f, std::string_view what)
    {
        return std::ranges::any_of(f.warnings(), [&](const IgesError &e) { return e.message.find(what) != std::string::npos; });
    }

    // line (1-based) of a position of a text
    std::size_t line_number(const std::string &text, std::size_t pos)
    {
        return std::size_t(std::ranges::count(text.substr(0, pos), '\n')) + 1;
    }
}

TEST(tests_iges_file, global_and_directory)
{
    const auto text = make_iges({{.type = 110, .params = "0.,0.,0.,1.,2.,3.;", .status = "01020600", .label = "AXIS", .subscript = 7},
                                 {.type = 116, .params = "1.5,2.5,-3.5;", .form = 0}});
    const auto f = parse_ok(text);
    EXPECT_EQ(f.start(), "gbs IGES reader test");
    const auto &g = f.global();
    EXPECT_EQ(g.param_delim, ',');
    EXPECT_EQ(g.record_delim, ';');
    EXPECT_EQ(g.product_id_sender, "product");
    EXPECT_EQ(g.file_name, "test.igs");
    EXPECT_EQ(g.units_flag, 2);
    EXPECT_EQ(g.units_name, "MM");
    EXPECT_DOUBLE_EQ(g.resolution, 1e-6);
    ASSERT_TRUE(g.max_coordinate.has_value());
    EXPECT_DOUBLE_EQ(*g.max_coordinate, 100.);
    EXPECT_EQ(g.author, "author");
    EXPECT_EQ(g.iges_version, 11);
    EXPECT_EQ(g.date_modified, "20261217.120000");

    ASSERT_EQ(f.size(), 2u);
    const auto line = f.entity(1);
    EXPECT_EQ(line.type(), 110);
    EXPECT_EQ(line.de().de, 1u);
    EXPECT_EQ(line.de().blank, 1);
    EXPECT_EQ(line.de().subordinate, 2);
    EXPECT_EQ(line.de().use, 6);
    EXPECT_EQ(line.de().hierarchy, 0);
    EXPECT_EQ(line.de().label, "AXIS");
    EXPECT_EQ(line.de().subscript, 7);
    EXPECT_EQ(line.de().line, line_number(text, text.find("D      1"))); // after the start and global lines
    EXPECT_EQ(line.line(), line_number(text, text.find("P      1")));
    ASSERT_EQ(line.size(), 6u);
    EXPECT_DOUBLE_EQ(line[6].as_real(), 3.);
    EXPECT_TRUE(line[7].empty()); // omitted at the end: default
    EXPECT_THROW(std::ignore = line.at(7), IgesAccessError);
    const auto pt = f.entity(3);
    EXPECT_EQ(pt.type(), 116);
    EXPECT_DOUBLE_EQ(pt[3].as_real(), -3.5);
    EXPECT_TRUE(f.warnings().empty());
    EXPECT_FALSE(f.find(2)); // even: a second line
    EXPECT_FALSE(f.find(5));
    EXPECT_THROW(std::ignore = f.entity(5), IgesAccessError);
    EXPECT_EQ(std::ranges::distance(f.entities()), 2);
}

TEST(tests_iges_file, numbers)
{
    const auto f = parse_ok(make_iges({{.type = 999, .params = "1.0D-3,.5,1.E5,-2.D0,-0.,+3,12, 4 2 ,3.,1.5d2,2e-1,7;"}}));
    const auto e = f.entity(1);
    ASSERT_EQ(e.size(), 12u);
    EXPECT_DOUBLE_EQ(e[1].as_real(), 1e-3);
    EXPECT_DOUBLE_EQ(e[2].as_real(), 0.5);
    EXPECT_DOUBLE_EQ(e[3].as_real(), 1e5);
    EXPECT_DOUBLE_EQ(e[4].as_real(), -2.);
    EXPECT_EQ(e[5].kind(), ParamKind::Real);
    EXPECT_TRUE(std::signbit(e[5].as_real()));
    EXPECT_EQ(e[6].kind(), ParamKind::Integer);
    EXPECT_EQ(e[6].as_int(), 3);
    EXPECT_EQ(e[7].as_int(), 12);
    EXPECT_EQ(e[8].as_int(), 42); // blanks ignored
    EXPECT_EQ(e[9].as_int(), 3);  // a real of integral value
    EXPECT_DOUBLE_EQ(e[10].as_real(), 150.);
    EXPECT_DOUBLE_EQ(e[11].as_real(), 0.2);
    EXPECT_DOUBLE_EQ(e[12].as_real(), 7.); // an integer as a real
    EXPECT_THROW(std::ignore = e[2].as_int(), IgesAccessError);
    EXPECT_THROW(std::ignore = e[1].as_string(), IgesAccessError);
}

TEST(tests_iges_file, numbers_whatever_the_locale)
{
    // a locale with a decimal comma does not change the reading (the parameter delimiter is ',' too)
    const auto text = make_iges({{.type = 999, .params = "1.25,2.5D1;"}}); // (snprintf of the helper follows the locale)
    const char *old = std::setlocale(LC_ALL, nullptr);
    const std::string saved = old ? old : "C";
    const bool french = std::setlocale(LC_ALL, "fr_FR.UTF-8") != nullptr || std::setlocale(LC_ALL, "de_DE.UTF-8") != nullptr;
    const auto f = parse_iges(text);
    std::setlocale(LC_ALL, saved.c_str());
    ASSERT_TRUE(f.has_value());
    EXPECT_DOUBLE_EQ(f->entity(1)[1].as_real(), 1.25);
    EXPECT_DOUBLE_EQ(f->entity(1)[2].as_real(), 25.);
    if (!french)
        MESSAGE("NOT TESTED: no locale with a decimal comma (fr_FR.UTF-8, de_DE.UTF-8) installed, only the C locale was tested");
}

TEST(tests_iges_file, number_cut_across_lines)
{
    // a writer that cuts its lines every 64 columns, in the middle of a number: the reader takes the
    // concatenation of the columns 1-64 (the generator of the test files cuts between parameters)
    const std::string x = "1.2345678901234567";
    const auto params = x + "," + x + "," + x + "," + x + ";"; // "999," + 3 x 19 columns: the 4th number on columns 62-79
    const auto text = make_iges({{.type = 999, .params = params}}, iges_tests::global(), ',', "cut", "\n", true);
    const auto f = parse_ok(text);
    const auto e = f.entity(1);
    ASSERT_EQ(e.de().param_lines, 2u);
    ASSERT_EQ(e.size(), 4u);
    for (std::size_t k = 1; k <= 4; ++k)
        EXPECT_DOUBLE_EQ(e[k].as_real(), 1.2345678901234567);
    // and a Global section cut in the middle of the resolution
    const auto g = parse_ok(make_iges({{.type = 116, .params = "1.,2.,3.;"}}, iges_tests::global(2, "2HMM", 1.2345e-6), ',', "cut", "\n", true));
    EXPECT_DOUBLE_EQ(g.global().resolution, 1.2345e-6);
}

TEST(tests_iges_file, cr_line_ends)
{
    // CR alone (old Mac systems), in a file without any LF
    const auto text = make_iges({{.type = 116, .params = "1.,2.,3.;"}}, iges_tests::global(), ',', "cr", "\r");
    const auto f = parse_ok(text);
    EXPECT_EQ(f.size(), 1u);
    EXPECT_DOUBLE_EQ(f.entity(1)[3].as_real(), 3.);
    EXPECT_TRUE(f.warnings().empty());
}

TEST(tests_iges_file, delimiters_refused)
{
    // a delimiter may not be a blank, a digit, nor one of + - . D E H (parts of numbers and Hollerith strings)
    auto file = [](char c) {
        const std::string d(1, c);
        return make_iges({{.type = 116, .params = "1." + d + "2." + d + "3.;"}}, iges_tests::global(2, "2HMM", 1e-6, c, ';'), c);
    };
    ASSERT_TRUE(parse_iges(file('/')).has_value()); // the same file with a valid delimiter
    for (const char c : std::string("+-.DEHdeh5"))
    {
        INFO("delimiter '" << c << "'");
        const auto f = parse_iges(file(c));
        ASSERT_FALSE(f.has_value());
        EXPECT_NE(f.error().message.find("invalid delimiters"), std::string::npos);
    }
}

TEST(tests_iges_file, empty_parameters_and_pointers)
{
    const auto f = parse_ok(make_iges({{.type = 999, .params = ",, 5,,-3,0;"}}));
    const auto e = f.entity(1);
    ASSERT_EQ(e.size(), 6u);
    EXPECT_TRUE(e[1].empty());
    EXPECT_TRUE(e[2].empty());
    EXPECT_EQ(e[1].as_int(17), 17);
    EXPECT_DOUBLE_EQ(e[2].as_real(2.5), 2.5);
    EXPECT_EQ(e[2].as_string(), "");
    EXPECT_EQ(e[3].as_pointer(), 5u);
    EXPECT_EQ(e[4].as_pointer(), 0u);
    EXPECT_THROW(std::ignore = e[5].as_pointer(), IgesAccessError);
    EXPECT_EQ(e[6].as_pointer(), 0u);
}

TEST(tests_iges_file, hollerith)
{
    // delimiters inside a string, and a string across two parameter lines: the blanks up to column 64 count
    std::string long_text(70, 'x');
    long_text[60] = ' ';
    long_text[61] = ',';
    long_text[62] = ';';
    const auto params = "5Ha,b;c,3H  x," + std::to_string(long_text.size()) + "H" + long_text + ",4Hlast;";
    const auto f = parse_ok(make_iges({{.type = 999, .params = params}}));
    const auto e = f.entity(1);
    ASSERT_EQ(e.size(), 4u);
    EXPECT_EQ(e[1].as_string(), "a,b;c");
    EXPECT_EQ(e[2].as_string(), "  x");
    EXPECT_EQ(e[3].as_string(), long_text);
    EXPECT_EQ(e[4].as_string(), "last");
    EXPECT_GT(e[4].line(), e[1].line()); // on the second parameter line
    EXPECT_THROW(std::ignore = e[1].as_real(), IgesAccessError);
}

TEST(tests_iges_file, hollerith_and_padded_lines)
{
    // blanks before a string are ignored; a string that ends a parameter line goes on at column 1 of the next
    // one, the blanks up to column 64 being part of it: "999," + 53 blanks + "6Habc  " fill the 64 columns
    const auto params = std::string(53, ' ') + "6Habc  d,2;";
    const auto text = make_iges({{.type = 999, .params = params}});
    const auto f = parse_ok(text);
    const auto e = f.entity(1);
    EXPECT_EQ(e.de().param_lines, 2u);
    ASSERT_EQ(e.size(), 2u);
    EXPECT_EQ(e[1].as_string(), "abc  d");
    EXPECT_EQ(e[2].as_int(), 2);
    EXPECT_EQ(e[2].line(), e[1].line() + 1);
    EXPECT_TRUE(f.warnings().empty());
}

TEST(tests_iges_file, custom_delimiters)
{
    const auto g = iges_tests::global(2, "2HMM", 1e-6, ';', '/');
    const auto f = parse_ok(make_iges({{.type = 116, .params = "1.;2.;3.;0/"}, {.type = 999, .params = "3Ha;b;5Hx/y,z/"}}, g, ';'));
    EXPECT_EQ(f.global().param_delim, ';');
    EXPECT_EQ(f.global().record_delim, '/');
    EXPECT_EQ(f.global().file_name, "test.igs");
    EXPECT_EQ(f.global().units_flag, 2);
    EXPECT_DOUBLE_EQ(f.entity(1)[3].as_real(), 3.);
    EXPECT_EQ(f.entity(3)[1].as_string(), "a;b");
    EXPECT_EQ(f.entity(3)[2].as_string(), "x/y,z");
}

TEST(tests_iges_file, defaulted_global)
{
    // every field after the delimiters left empty: the defaults of the standard (inches)
    const auto f = parse_ok(make_iges({{.type = 116, .params = "1.,2.,3.;"}}, ",,;"));
    EXPECT_EQ(f.global().units_flag, 1);
    EXPECT_DOUBLE_EQ(f.global().model_scale, 1.);
    EXPECT_FALSE(f.global().max_coordinate.has_value());
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(f.global().units_flag), 25.4);
}

TEST(tests_iges_file, line_ends_and_short_lines)
{
    const std::vector<Ent> ents{{.type = 116, .params = "1.,2.,3.;"}};
    // CR LF, and a 0x1A (end of file of old systems) at the end
    {
        auto text = make_iges(ents, iges_tests::global(), ',', "crlf", "\r\n") + "\x1A";
        const auto f = parse_ok(text);
        EXPECT_DOUBLE_EQ(f.entity(1)[2].as_real(), 2.);
        EXPECT_TRUE(f.warnings().empty());
    }
    // records of 80 columns without line ends
    {
        auto text = make_iges(ents, iges_tests::global(), ',', "records", "");
        const auto f = parse_ok(text);
        EXPECT_DOUBLE_EQ(f.entity(1)[3].as_real(), 3.);
    }
    // lines longer than 80 columns (trailing blanks): the columns after the 80th are ignored, with a warning
    {
        auto text = make_iges(ents);
        std::string longer;
        std::size_t pos = 0;
        while (pos < text.size())
        {
            const auto e = text.find('\n', pos);
            longer += text.substr(pos, e - pos) + "   \n"; // 83 columns
            pos = e + 1;
        }
        const auto f = parse_ok(longer);
        EXPECT_DOUBLE_EQ(f.entity(1)[1].as_real(), 1.);
        EXPECT_TRUE(has_warning(f, "longer than 80"));
    }
}

TEST(tests_iges_file, start_line_shorter_than_80)
{
    // a line with its sequence number but cut after column 73 (some editors): columns 74-80 missing, the
    // sequence check warns but the file is read
    auto text = make_iges({{.type = 116, .params = "1.,2.,3.;"}});
    const auto e = text.find('\n');
    text.erase(73, e - 73); // the Start line ends at its section letter
    const auto f = parse_ok(text);
    EXPECT_TRUE(has_warning(f, "sequence number"));
    EXPECT_DOUBLE_EQ(f.entity(1)[1].as_real(), 1.);
}

TEST(tests_iges_file, errors)
{
    const std::vector<Ent> ents{{.type = 116, .params = "1.,2.,3.;"}};
    const auto good = make_iges(ents);
    // odd number of D lines: error with its line
    {
        auto text = good;
        const auto d2 = text.find("D      2");
        const auto b = text.rfind('\n', d2) + 1;
        const auto e = text.find('\n', d2) + 1;
        text.erase(b, e - b);
        const auto f = parse_iges(text);
        ASSERT_FALSE(f);
        EXPECT_EQ(f.error().section, Section::Directory);
        EXPECT_EQ(f.error().line, line_number(text, text.find("D      1")));
        EXPECT_NE(f.error().message.find("odd number"), std::string::npos);
    }
    // a line shorter than 73 columns
    {
        auto text = good;
        const auto d1 = text.find("D      1");
        const auto b = text.rfind('\n', d1) + 1;
        text.erase(b + 40, d1 + 8 - (b + 40));
        const auto f = parse_iges(text);
        ASSERT_FALSE(f);
        EXPECT_EQ(f.error().line, line_number(text, b));
        EXPECT_EQ(f.error().column, 41u);
    }
    // sections out of order
    {
        auto text = good;
        const auto g1 = text.find("G      1");
        const auto b = text.rfind('\n', g1) + 1;
        const auto e = text.find('\n', g1) + 1;
        const auto g = text.substr(b, e - b);
        text.erase(b, e - b);
        text.insert(text.find("T      1") - 72, g); // before the Terminate line, after P
        const auto f = parse_iges(text);
        ASSERT_FALSE(f);
        EXPECT_NE(f.error().message.find("order"), std::string::npos);
    }
    // binary and compressed forms
    for (const char c : {'B', 'C'})
    {
        auto text = good;
        text[72] = c;
        const auto f = parse_iges(text);
        ASSERT_FALSE(f);
        EXPECT_NE(f.error().message.find("not supported"), std::string::npos);
        EXPECT_EQ(f.error().line, 1u);
    }
    // invalid integer in a directory entry field
    {
        auto text = good;
        const auto d1 = text.find("     116");
        text[d1 + 3] = 'x';
        const auto f = parse_iges(text);
        ASSERT_FALSE(f);
        EXPECT_EQ(f.error().section, Section::Directory);
        EXPECT_EQ(f.error().column, 1u);
    }
    // not an IGES file
    {
        const auto f = parse_iges("ISO-10303-21;\nHEADER;\n");
        ASSERT_FALSE(f);
    }
    {
        const auto f = parse_iges("");
        ASSERT_FALSE(f);
    }
    // a file that cannot be read
    {
        const auto f = read_iges_text_file("/nonexistent/file.igs");
        ASSERT_FALSE(f);
        EXPECT_NE(f.error().message.find("cannot open"), std::string::npos);
    }
}

TEST(tests_iges_file, truncated_parameter_data)
{
    // the last entity points to parameter lines beyond the file: it is invalid, the file is read
    auto text = make_iges({{.type = 116, .params = "1.,2.,3.;"}, {.type = 116, .params = "4.,5.,6.;"}});
    const auto p2 = text.find("P      2");
    const auto b = text.rfind('\n', p2) + 1;
    const auto e = text.find('\n', p2) + 1;
    text.erase(b, e - b);
    const auto f = parse_ok(text);
    ASSERT_EQ(f.size(), 2u);
    EXPECT_TRUE(f.entity(1).valid());
    const auto bad = f.entity(3);
    EXPECT_FALSE(bad.valid());
    EXPECT_NE(bad.error().find("truncated"), std::string::npos);
    EXPECT_THROW(std::ignore = bad[1], IgesAccessError);
    EXPECT_THROW(std::ignore = bad.size(), IgesAccessError);
    EXPECT_TRUE(has_warning(f, "Terminate section counts 2 P"));
}

TEST(tests_iges_file, overlapping_parameter_data)
{
    // the second entity points to the P line of the first one: invalid (each P line belongs to one entity;
    // overlapping ranges would make the reading quadratic), the first and the third read
    auto text = make_iges({{.type = 116, .params = "1.,2.,3.;"}, {.type = 116, .params = "4.,5.,6.;"}, {.type = 116, .params = "7.,8.,9.;"}});
    const auto d3 = text.find("D      3");
    const auto b = text.rfind('\n', d3) + 1;
    ASSERT_EQ(text.substr(b + 8, 8), "       2");
    text.replace(b + 8, 8, "       1");
    const auto f = parse_ok(text);
    ASSERT_EQ(f.size(), 3u);
    EXPECT_TRUE(f.entity(1).valid());
    EXPECT_TRUE(f.entity(5).valid());
    const auto bad = f.entity(3);
    EXPECT_FALSE(bad.valid());
    EXPECT_NE(bad.error().find("overlap"), std::string::npos) << bad.error();
    EXPECT_NE(bad.error().find("directory entry 1"), std::string::npos) << bad.error();
}

TEST(tests_iges_file, invalid_parameters)
{
    // a malformed real, a Hollerith string longer than the data, a first parameter that is not the type:
    // these entities are invalid, the others read
    auto text = make_iges({{.type = 116, .params = "1.,2.x,3.;"},
                           {.type = 999, .params = "90Habc;"},
                           {.type = 116, .params = "1.,2.,3.;"},
                           {.type = 116, .params = "1.,2.,3."}});
    const auto pos = text.find("116,1.,2.,3.;");
    text.replace(pos, 3, "117");
    const auto f = parse_ok(text);
    EXPECT_FALSE(f.entity(1).valid());
    EXPECT_NE(f.entity(1).error().find("invalid real"), std::string::npos);
    EXPECT_NE(f.entity(1).error().find("column"), std::string::npos);
    EXPECT_FALSE(f.entity(3).valid());
    EXPECT_NE(f.entity(3).error().find("Hollerith"), std::string::npos);
    EXPECT_FALSE(f.entity(5).valid());
    EXPECT_NE(f.entity(5).error().find("entity type"), std::string::npos);
    EXPECT_FALSE(f.entity(7).valid()); // no record delimiter
    EXPECT_NE(f.entity(7).error().find("record delimiter"), std::string::npos);
}

TEST(tests_iges_file, warnings)
{
    auto text = make_iges({{.type = 116, .params = "1.,2.,3.;"}});
    // Terminate section wrong and the back pointer of the P line wrong
    const auto t = text.find("D      2P");
    text.replace(t, 9, "D      4P");
    const auto p1 = text.find("      1P      1");
    text.replace(p1, 7, "      9");
    const auto f = parse_ok(text);
    EXPECT_TRUE(has_warning(f, "counts 4 D lines"));
    EXPECT_TRUE(has_warning(f, "points back to directory entry 9"));
    const auto w = std::ranges::find_if(f.warnings(), [](const IgesError &e) { return e.section == Section::Parameter; });
    ASSERT_NE(w, f.warnings().end());
    EXPECT_EQ(w->line, f.entity(1).line());
    EXPECT_EQ(w->column, 66u);
    // no Terminate section
    auto no_t = make_iges({{.type = 116, .params = "1.,2.,3.;"}});
    no_t.erase(no_t.rfind("S      1G"));
    EXPECT_TRUE(has_warning(parse_ok(no_t), "missing Terminate"));
}

TEST(tests_iges_file, additional_pointers)
{
    // a point with 1 associativity (DE 3) and 2 properties (DE 5 and 7)
    const auto f = parse_ok(make_iges({{.type = 116, .params = "1.,2.,3.,0,1,3,2,5,7;"}}));
    const auto a = f.entity(1).additional(4);
    EXPECT_EQ(a.associativities, std::vector<std::uint32_t>{3});
    EXPECT_EQ(a.properties, (std::vector<std::uint32_t>{5, 7}));
    const auto none = f.entity(1).additional(9);
    EXPECT_TRUE(none.associativities.empty());
    EXPECT_TRUE(none.properties.empty());
}

TEST(tests_iges_file, units)
{
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(1), 25.4);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(2), 1.);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(4), 304.8);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(5), 1609344.);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(6), 1000.);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(7), 1e6);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(8), 0.0254);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(9), 1e-3);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(10), 10.);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(11), 2.54e-5);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(3, "INCH"), 25.4);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(3, "in"), 25.4);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(3, "M"), 1000.);
    EXPECT_DOUBLE_EQ(*unit_mm_of_flag(3, "UIN"), 2.54e-5);
    EXPECT_FALSE(unit_mm_of_flag(3, "FURLONG"));
    EXPECT_FALSE(unit_mm_of_flag(12));
    EXPECT_FALSE(unit_mm_of_flag(0));
    EXPECT_EQ(unit_name_of_flag(2), "MM");
    EXPECT_EQ(unit_name_of_flag(3, "CM"), "CM");
}
