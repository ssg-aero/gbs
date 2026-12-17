#pragma once

/**
 * @file file.h
 * @brief Reader of the syntax of IGES files (Initial Graphics Exchange Specification 5.3, ASCII
 * fixed-line form).
 *
 * Design: docs/sources/design/iges_reader.md, section 2.
 *
 * This layer only reads the structure of the file: the Start and Global sections, the Directory
 * Entry (DE) of every entity and its Parameter Data (P) split into parameters. It knows nothing of
 * the entities: a 126 is just an entity of type 126 with its parameters. The translation into gbs
 * geometry is gbs-io/iges/geometry.h.
 *
 * Fixed-line form: 80 columns, the section letter in column 73 (S, G, D, P, T) and the sequence
 * number in columns 74-80. A line of 73 to 79 columns (an editor that cut the trailing blanks of the
 * sequence number) is read as if padded with blanks; a line shorter than 73 columns has no section
 * letter and is an error (the line cannot be classified). A line feed, a CR LF, or a CR alone (when the
 * file has no line feed at all) ends a line; a file written as 80-column records without line ends is
 * read as well. The binary form and the compressed ASCII form are refused with an explicit error.
 *
 * Errors: a file whose Global or Directory Entry section cannot be read is refused (IgesError, with
 * its line and column); the parameters of an entity that cannot be read (truncated file, malformed
 * parameter) make that entity invalid only, the error raised when it is accessed (IgesAccessError).
 * Inconsistencies that do not prevent the reading (Terminate section, sequence numbers, back pointers
 * of the parameter lines) are warnings.
 *
 * Reals are read whatever the global C locale (gbs-io/real_format.h), with the exponent letters E
 * and D of FORTRAN.
 */

#include <gbs-io/files.h>
#include <gbs-io/real_format.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace gbs::iges
{
    /// Sections of an IGES file, by their letter in column 73.
    enum class Section : char
    {
        Start = 'S',
        Global = 'G',
        Directory = 'D',
        Parameter = 'P',
        Terminate = 'T',
    };

    /// Error or warning on the syntax of a file: its position (1-based line of the file and column,
    /// 0 when not known), its section and what went wrong.
    struct IgesError
    {
        std::size_t line{}, column{};
        Section section{Section::Start};
        std::string message;
    };

    /// "line 12, column 3 (section D): message"
    [[nodiscard]] inline std::string to_string(const IgesError &e)
    {
        std::string s;
        if (e.line)
        {
            s = "line " + std::to_string(e.line);
            if (e.column)
                s += ", column " + std::to_string(e.column);
            s += std::string(" (section ") + static_cast<char>(e.section) + "): ";
        }
        return s + e.message;
    }

    /// Raised by the views for a parameter of the wrong kind, a missing parameter, an unknown DE pointer or an
    /// entity whose parameters could not be read (content error, not syntax).
    class IgesAccessError : public std::runtime_error
    {
    public:
        using std::runtime_error::runtime_error;
    };

    /// Kind of a parameter: Empty for a defaulted (omitted) parameter, String for a Hollerith string (decoded).
    enum class ParamKind : std::uint8_t
    {
        Empty,
        Integer,
        Real,
        String,
    };

    /// The 26 parameters of the Global section, with the defaults of the standard for those left empty.
    struct GlobalSection
    {
        char param_delim{','}, record_delim{';'};
        std::string product_id_sender, file_name, native_system, preprocessor_version;
        int integer_bits{32}, single_exponent{38}, single_significance{6}, double_exponent{308}, double_significance{15};
        std::string product_id_receiver;
        double model_scale{1.};
        int units_flag{1};      ///< 1 inch (the default of the standard), 2 mm, 3 named (units_name), 4 ft...
        std::string units_name; ///< e.g. "MM", "INCH"
        int line_weight_gradations{1};
        double max_line_weight{};
        std::string date_generated;
        double resolution{};                ///< minimum user-intended resolution, in the unit of the file
        std::optional<double> max_coordinate; ///< approximate largest coordinate value, if given
        std::string author, organization;
        int iges_version{3}, drafting_standard{};
        std::string date_modified, application_protocol;
    };

    /// Directory Entry of an entity: two lines of 18 fields of 8 columns.
    struct DirectoryEntry
    {
        std::uint32_t de{};          ///< sequence number of its first line (odd), the "DE pointer" of the entity
        int type{}, form{};
        std::uint32_t param_start{}, param_lines{}; ///< first P line (sequence number) and number of P lines
        std::int32_t structure{}, line_font{}, level{}, view{}, label_display{}, line_weight{}, color{};
        std::uint32_t transform{};   ///< DE pointer of the transformation matrix (124), 0 if none
        std::uint8_t blank{}, subordinate{}, use{}, hierarchy{}; ///< status number, field 9 (4 x 2 digits)
        std::string label;           ///< entity label (8 columns), blanks removed
        std::int32_t subscript{};    ///< entity subscript number
        std::size_t line{};          ///< line of the file of its first line
    };

    class IgesFile;

    namespace detail
    {
        /// One parameter: 24 bytes.
        struct Param
        {
            union
            {
                std::int64_t i;
                double r;
                std::uint32_t str[2]; ///< String: offset and length in IgesFile::chars_
            } v{};
            std::uint32_t offset{}; ///< position in the concatenated parameter text of its entity (its line)
            ParamKind kind{ParamKind::Empty};
        };

        struct Entity
        {
            DirectoryEntry de;
            std::uint32_t first{}, count{}; ///< parameters (the type number excluded) in IgesFile::params_
            std::size_t p_line{};            ///< line of the file of its first parameter line (0: none)
            std::string error;               ///< why its parameters could not be read (empty: valid)
        };

        // ASCII character classes: unlike <cctype>, independent of the global C locale
        constexpr bool is_digit(char c) noexcept { return c >= '0' && c <= '9'; }
        constexpr bool is_space(char c) noexcept { return c == ' ' || c == '\t'; }

        inline std::string_view trim(std::string_view s)
        {
            while (!s.empty() && is_space(s.front()))
                s.remove_prefix(1);
            while (!s.empty() && (is_space(s.back()) || s.back() == '\0'))
                s.remove_suffix(1);
            return s;
        }

        /// Integer of a field with blanks anywhere (FORTRAN reads blanks as nothing); empty: 0.
        inline std::optional<std::int64_t> parse_int(std::string_view s)
        {
            std::string digits;
            for (const char c : s)
                if (!is_space(c))
                    digits += c;
            if (digits.empty())
                return 0;
            std::size_t b = digits.front() == '+' ? 1 : 0;
            std::int64_t v{};
            const auto *end = digits.data() + digits.size();
            const auto [p, ec] = std::from_chars(digits.data() + b, end, v);
            if (ec != std::errc{} || p != end)
                return std::nullopt;
            return v;
        }

        /// Real of a numeric token: exponent D or d (FORTRAN double precision) read as E, "1." and ".5" accepted.
        inline std::optional<double> parse_real(std::string_view s)
        {
            char small[64];
            std::string large;
            char *buf = small;
            if (s.size() >= sizeof small)
            {
                large.resize(s.size());
                buf = large.data();
            }
            for (std::size_t k = 0; k < s.size(); ++k)
                buf[k] = s[k] == 'D' || s[k] == 'd' ? 'E' : s[k];
            double r{};
            if (io::parse_real(std::string_view{buf, s.size()}, r) != std::errc{})
                return std::nullopt;
            return r;
        }

        /// A token of a parameter list: its kind, its value, and where it starts.
        struct Token
        {
            ParamKind kind{ParamKind::Empty};
            std::int64_t i{};
            double r{};
            std::string_view str; ///< Hollerith content, in the text
            std::size_t start{};
        };

        /**
         * Reads the parameters of `text` (Global section or Parameter Data of an entity, delimited by `pd`
         * and ended by `rd`), giving each to put(Token). Blanks outside Hollerith strings are ignored;
         * two delimiters in a row give an Empty parameter. Returns the position and message of an error.
         */
        template <class Put>
        std::optional<std::pair<std::size_t, std::string>> tokenize(std::string_view text, char pd, char rd, std::size_t from, Put &&put)
        {
            std::size_t i = from;
            std::string buf;
            for (;;)
            {
                while (i < text.size() && is_space(text[i]))
                    ++i;
                Token t;
                t.start = i;
                if (i >= text.size())
                    return std::make_pair(i, std::string("record delimiter missing"));
                // Hollerith string: digits then H
                std::size_t j = i;
                while (j < text.size() && is_digit(text[j]))
                    ++j;
                if (j > i && j < text.size() && (text[j] == 'H' || text[j] == 'h'))
                {
                    std::size_t n{};
                    if (std::from_chars(text.data() + i, text.data() + j, n).ec != std::errc{} || n > text.size() - j - 1)
                        return std::make_pair(i, std::string("Hollerith string longer than the parameters"));
                    t.kind = ParamKind::String;
                    t.str = text.substr(j + 1, n);
                    i = j + 1 + n;
                    while (i < text.size() && is_space(text[i]))
                        ++i;
                }
                else
                {
                    buf.clear();
                    while (i < text.size() && text[i] != pd && text[i] != rd)
                    {
                        if (!is_space(text[i]))
                            buf += text[i];
                        ++i;
                    }
                    if (buf.empty())
                        t.kind = ParamKind::Empty;
                    else if (buf.find_first_of(".EeDd") != std::string::npos)
                    {
                        const auto r = parse_real(buf);
                        if (!r)
                            return std::make_pair(t.start, "invalid real '" + buf.substr(0, 40) + "'");
                        t.kind = ParamKind::Real;
                        t.r = *r;
                    }
                    else
                    {
                        const auto v = parse_int(buf);
                        if (!v)
                            return std::make_pair(t.start, "invalid parameter '" + buf.substr(0, 40) + "'");
                        t.kind = ParamKind::Integer;
                        t.i = *v;
                    }
                }
                if (i >= text.size())
                    return std::make_pair(i, std::string("record delimiter missing"));
                if (text[i] != pd && text[i] != rd)
                    return std::make_pair(i, std::string("expected a parameter delimiter after a Hollerith string"));
                put(t);
                if (text[i++] == rd)
                    return std::nullopt;
            }
        }

        constexpr std::size_t max_warnings = 1000;
    } // namespace detail

    /// Read-only view of one parameter of an entity.
    class ParamView
    {
        const IgesFile *f_{};
        const detail::Param *p_{}; // null: a parameter omitted at the end of the list (Empty)
        std::uint32_t entity_{};

    public:
        ParamView() = default;
        ParamView(const IgesFile *f, const detail::Param *p, std::uint32_t entity) : f_{f}, p_{p}, entity_{entity} {}

        [[nodiscard]] ParamKind kind() const noexcept { return p_ ? p_->kind : ParamKind::Empty; }
        [[nodiscard]] bool empty() const noexcept { return kind() == ParamKind::Empty; }
        /// Integer; a real of integral value is accepted ("3."); Empty gives `def`.
        [[nodiscard]] std::int64_t as_int(std::int64_t def = 0) const;
        /// Real; an integer is accepted; Empty gives `def`.
        [[nodiscard]] double as_real(double def = 0.) const;
        /// Hollerith string; Empty gives "".
        [[nodiscard]] std::string_view as_string() const;
        /// DE pointer: 0 (null) or a positive integer; Empty gives 0, a negative pointer throws.
        [[nodiscard]] std::uint32_t as_pointer() const;
        /// Line of the file where the parameter starts (diagnostics).
        [[nodiscard]] std::size_t line() const;
    };

    /// Read-only view of an entity: its directory entry and its parameters, numbered from 1 as in the
    /// standard (the entity type number, before them, is not counted).
    class EntityView
    {
        const IgesFile *f_{};
        std::uint32_t i_{};

        const detail::Entity &e() const;

    public:
        EntityView(const IgesFile *f, std::uint32_t i) : f_{f}, i_{i} {}

        [[nodiscard]] const DirectoryEntry &de() const { return e().de; }
        [[nodiscard]] int type() const { return e().de.type; }
        [[nodiscard]] int form() const { return e().de.form; }
        /// False if its parameters could not be read (error()).
        [[nodiscard]] bool valid() const { return e().error.empty(); }
        [[nodiscard]] const std::string &error() const { return e().error; }
        /// Line of the file of its first parameter line, else of its directory entry.
        [[nodiscard]] std::size_t line() const { return e().p_line ? e().p_line : e().de.line; }
        /// Number of parameters (own parameters and additional pointers). Throws for an invalid entity.
        [[nodiscard]] std::size_t size() const;
        /// Parameter k (1-based); beyond size(), Empty (parameters omitted at the end take their default).
        /// Throws for an invalid entity.
        [[nodiscard]] ParamView operator[](std::size_t k) const;
        /// Parameter k (1-based); throws IgesAccessError beyond size().
        [[nodiscard]] ParamView at(std::size_t k) const;

        /// The additional pointers after the `own` parameters of the entity: NA associativity pointers,
        /// then NP property pointers (both lists may be omitted).
        struct Additional
        {
            std::vector<std::uint32_t> associativities, properties;
        };
        [[nodiscard]] Additional additional(std::size_t own) const;
    };

    /**
     * @brief Content of an IGES file: Start and Global sections, the entities by DE pointer, and the
     * warnings of the reading.
     */
    class IgesFile
    {
        friend class ParamView;
        friend class EntityView;
        friend class IgesParser;

        std::string start_;
        GlobalSection global_;
        std::vector<detail::Entity> entities_;
        std::vector<detail::Param> params_;
        std::string chars_; ///< Hollerith strings of the parameters
        std::vector<std::size_t> p_lines_; ///< P sequence number - 1 -> line of the file
        std::vector<IgesError> warnings_;

        static constexpr std::uint32_t npos = std::numeric_limits<std::uint32_t>::max();

        std::uint32_t index(std::uint32_t de) const
        {
            if (de == 0 || de % 2 == 0 || (de - 1) / 2 >= entities_.size())
                return npos;
            return (de - 1) / 2;
        }

    public:
        /// Text of the Start section (columns 1-72 of its lines, trailing blanks removed, one line each).
        [[nodiscard]] const std::string &start() const noexcept { return start_; }
        [[nodiscard]] const GlobalSection &global() const noexcept { return global_; }
        /// Number of entities (directory entries).
        [[nodiscard]] std::size_t size() const noexcept { return entities_.size(); }
        [[nodiscard]] bool contains(std::uint32_t de) const { return index(de) != npos; }
        /// Entity of a DE pointer, nullopt if there is none (even or out of range).
        [[nodiscard]] std::optional<EntityView> find(std::uint32_t de) const
        {
            const auto i = index(de);
            if (i == npos)
                return std::nullopt;
            return EntityView{this, i};
        }
        /// Entity of a DE pointer; throws IgesAccessError if there is none.
        [[nodiscard]] EntityView entity(std::uint32_t de) const
        {
            if (auto e = find(de))
                return *e;
            throw IgesAccessError("pointer to a missing directory entry " + std::to_string(de));
        }
        /// Every entity, in file order. The view (and its EntityView) refers to this file, which must outlive
        /// it: `for (auto e : parse_iges(text)->entities())` iterates a destroyed temporary before C++23's
        /// lifetime extension in range-for (P2718, not in every compiler): keep the IgesFile in a variable.
        [[nodiscard]] auto entities() const
        {
            return std::views::iota(std::uint32_t{0}, std::uint32_t(entities_.size())) |
                   std::views::transform([this](std::uint32_t i) { return EntityView{this, i}; });
        }
        /// Inconsistencies that did not prevent the reading.
        [[nodiscard]] std::span<const IgesError> warnings() const noexcept { return warnings_; }
    };

    // ---- view implementations ---------------------------------------------------

    inline const detail::Entity &EntityView::e() const { return f_->entities_[i_]; }

    inline std::size_t EntityView::size() const
    {
        if (!valid())
            throw IgesAccessError("entity " + std::to_string(de().de) + " (type " + std::to_string(type()) + "): " + error());
        return e().count;
    }

    inline ParamView EntityView::operator[](std::size_t k) const
    {
        const auto n = size();
        if (k == 0 || k > n)
            return ParamView{f_, nullptr, i_};
        return ParamView{f_, &f_->params_[e().first + k - 1], i_};
    }

    inline ParamView EntityView::at(std::size_t k) const
    {
        if (k == 0 || k > size())
            throw IgesAccessError("entity " + std::to_string(de().de) + " (type " + std::to_string(type()) + "): parameter " +
                                  std::to_string(k) + " missing (" + std::to_string(size()) + " parameters)");
        return (*this)[k];
    }

    inline EntityView::Additional EntityView::additional(std::size_t own) const
    {
        Additional a;
        const auto n = size();
        std::size_t k = own + 1;
        auto list = [&](std::vector<std::uint32_t> &out) {
            if (k > n)
                return;
            const auto count = (*this)[k++].as_int();
            for (std::int64_t j = 0; j < count && k <= n; ++j, ++k)
                if (const auto v = (*this)[k].as_int(); v > 0)
                    out.push_back(std::uint32_t(v));
        };
        list(a.associativities);
        list(a.properties);
        return a;
    }

    namespace detail
    {
        [[noreturn]] inline void wrong_kind(const IgesFile *, ParamKind got, const char *want, std::size_t line)
        {
            constexpr const char *names[] = {"empty", "integer", "real", "string"};
            throw IgesAccessError("line " + std::to_string(line) + ": expected " + want + ", got " + names[static_cast<int>(got)] + " parameter");
        }
    } // namespace detail

    inline std::int64_t ParamView::as_int(std::int64_t def) const
    {
        switch (kind())
        {
        case ParamKind::Empty: return def;
        case ParamKind::Integer: return p_->v.i;
        case ParamKind::Real:
            if (const double r = p_->v.r; std::nearbyint(r) == r && std::abs(r) < 9e15)
                return static_cast<std::int64_t>(r);
            break;
        default: break;
        }
        detail::wrong_kind(f_, kind(), "an integer", line());
    }

    inline double ParamView::as_real(double def) const
    {
        switch (kind())
        {
        case ParamKind::Empty: return def;
        case ParamKind::Integer: return double(p_->v.i);
        case ParamKind::Real: return p_->v.r;
        default: detail::wrong_kind(f_, kind(), "a real", line());
        }
    }

    inline std::string_view ParamView::as_string() const
    {
        if (kind() == ParamKind::Empty)
            return {};
        if (kind() != ParamKind::String)
            detail::wrong_kind(f_, kind(), "a Hollerith string", line());
        return std::string_view{f_->chars_}.substr(p_->v.str[0], p_->v.str[1]);
    }

    inline std::uint32_t ParamView::as_pointer() const
    {
        const auto v = as_int(0);
        if (v < 0 || v > std::int64_t(std::numeric_limits<std::uint32_t>::max()))
            throw IgesAccessError("line " + std::to_string(line()) + ": invalid DE pointer " + std::to_string(v));
        return std::uint32_t(v);
    }

    inline std::size_t ParamView::line() const
    {
        const auto &e = f_->entities_[entity_];
        if (!p_ || !e.p_line)
            return e.p_line ? e.p_line : e.de.line;
        // 64 columns of parameters per line
        const auto k = (e.de.param_start - 1) + p_->offset / 64;
        return k < f_->p_lines_.size() ? f_->p_lines_[k] : e.p_line;
    }

    // =========================================================================
    // Parser
    // =========================================================================

    class IgesParser
    {
        struct Line
        {
            std::string_view text; ///< 80 columns at most (shorter lines are padded when read)
            std::size_t number{};  ///< line of the file
        };

        std::string_view text_;
        IgesFile f_;
        std::vector<Line> s_, g_, d_, p_, t_;

        using Err = std::unexpected<IgesError>;

        void warn(std::size_t line, std::size_t column, Section s, std::string msg)
        {
            if (f_.warnings_.size() < detail::max_warnings)
                f_.warnings_.push_back({line, column, s, std::move(msg)});
            else if (f_.warnings_.size() == detail::max_warnings)
                f_.warnings_.push_back({0, 0, s, "more warnings not reported"});
        }

        /// Columns [from, from + n) of a line (0-based), padded with blanks.
        static std::string_view cols(const Line &l, std::size_t from, std::size_t n)
        {
            if (from >= l.text.size())
                return {};
            return l.text.substr(from, std::min(n, l.text.size() - from));
        }

        /// Sequence number of a line (columns 74-80); nullopt if unreadable.
        static std::optional<std::int64_t> sequence(const Line &l) { return detail::parse_int(cols(l, 73, 7)); }

        /// Splits the text into lines and sections.
        std::optional<IgesError> split()
        {
            std::string_view t = text_;
            if (t.starts_with("\xEF\xBB\xBF")) // UTF-8 byte order mark
                t.remove_prefix(3);
            // line ends, blanks and the end-of-file character 0x1A of old systems after the last line
            while (!t.empty() && (t.back() == '\n' || t.back() == '\r' || t.back() == '\x1A' || detail::is_space(t.back())))
                t.remove_suffix(1);
            // the line end: LF (and CR LF), or CR alone in a file without any LF (old Mac systems); records of 80
            // columns without any line end
            const bool lf = t.find('\n') != std::string_view::npos;
            const char eol = !lf && t.find('\r') != std::string_view::npos ? '\r' : '\n';
            const bool records = t.size() > 80 && !lf && eol == '\n';
            std::size_t number = 0, pos = 0;
            Section last = Section::Start;
            bool long_lines = false, blank_lines = false;
            while (pos < t.size())
            {
                std::string_view l;
                if (records)
                {
                    l = t.substr(pos, 80);
                    pos += 80;
                }
                else
                {
                    const auto e = std::min(t.find(eol, pos), t.size());
                    l = t.substr(pos, e - pos);
                    pos = e + 1;
                }
                ++number;
                while (!l.empty() && (l.back() == '\r' || l.back() == '\x1A'))
                    l.remove_suffix(1);
                if (detail::trim(l).empty())
                {
                    blank_lines = true;
                    continue;
                }
                if (l.size() < 73)
                    return IgesError{number, l.size() + 1, last, "line shorter than 73 columns: no section letter in column 73"};
                if (l.size() > 80)
                {
                    if (!long_lines)
                        warn(number, 81, Section(l[72]), "line longer than 80 columns (the columns after the 80th are ignored)");
                    long_lines = true;
                    l = l.substr(0, 80);
                }
                const char c = l[72];
                std::vector<Line> *into = nullptr;
                switch (c)
                {
                case 'S': into = &s_; break;
                case 'G': into = &g_; break;
                case 'D': into = &d_; break;
                case 'P': into = &p_; break;
                case 'T': into = &t_; break;
                case 'B':
                case 'F':
                    return IgesError{number, 73, last, "binary IGES file: not supported (only the ASCII fixed-line form is)"};
                case 'C':
                    return IgesError{number, 73, last, "compressed ASCII IGES file: not supported (only the ASCII fixed-line form is)"};
                default:
                    return IgesError{number, 73, last, std::string("invalid section letter '") + (c >= ' ' && c <= '~' ? std::string(1, c) : std::string("?")) + "' in column 73"};
                }
                const auto sec = Section(c);
                // order S, G, D, P, T
                constexpr std::string_view order = "SGDPT";
                if (order.find(c) < order.find(static_cast<char>(last)))
                    return IgesError{number, 73, sec, std::string("section ") + c + " after section " + static_cast<char>(last) + ": sections must come in the order S, G, D, P, T"};
                last = sec;
                into->push_back({l, number});
            }
            if (blank_lines)
                warn(0, 0, Section::Start, "blank lines ignored");
            return std::nullopt;
        }

        /// Warns once per section about sequence numbers that do not run 1, 2, 3...
        void check_sequence(const std::vector<Line> &lines, Section s)
        {
            for (std::size_t k = 0; k < lines.size(); ++k)
                if (sequence(lines[k]) != std::int64_t(k + 1))
                {
                    warn(lines[k].number, 74, s, "sequence number " + std::string(detail::trim(cols(lines[k], 73, 7))) + " where " + std::to_string(k + 1) +
                                                     " was expected (lines are taken in file order)");
                    return;
                }
        }

        std::optional<IgesError> read_start()
        {
            for (const auto &l : s_)
            {
                if (!f_.start_.empty())
                    f_.start_ += '\n';
                auto c = cols(l, 0, 72);
                while (!c.empty() && c.back() == ' ')
                    c.remove_suffix(1);
                f_.start_ += c;
            }
            return std::nullopt;
        }

        std::optional<IgesError> read_global()
        {
            if (g_.empty())
                return IgesError{s_.empty() ? 1 : s_.back().number + 1, 1, Section::Global, "missing Global section"};
            std::string text;
            for (const auto &l : g_)
            {
                const auto c = cols(l, 0, 72);
                text += c;
                text.append(72 - c.size(), ' ');
            }
            auto at = [&](std::size_t pos) { // position in the concatenation -> line and column
                const auto k = std::min(pos / 72, g_.size() - 1);
                return std::pair{g_[k].number, pos - k * 72 + 1};
            };
            auto error = [&](std::size_t pos, std::string msg) {
                const auto [line, col] = at(pos);
                return IgesError{line, col, Section::Global, std::move(msg)};
            };
            auto &g = f_.global_;
            // the delimiters: "1Hx" or nothing (default ',' and ';')
            std::size_t i = 0;
            auto skip = [&] {
                while (i < text.size() && detail::is_space(text[i]))
                    ++i;
            };
            auto delimiter = [&](char def, char &out) -> std::optional<IgesError> {
                skip();
                if (text.compare(i, 2, "1H") == 0 || text.compare(i, 2, "1h") == 0)
                {
                    if (i + 2 >= text.size())
                        return error(i, "truncated delimiter");
                    out = text[i + 2];
                    i += 3;
                }
                else
                    out = def;
                return std::nullopt;
            };
            if (auto e = delimiter(',', g.param_delim))
                return e;
            skip();
            if (i >= text.size() || text[i] != g.param_delim)
                return error(i, std::string("expected the parameter delimiter '") + g.param_delim + "' after field 1 of the Global section");
            ++i;
            if (auto e = delimiter(';', g.record_delim))
                return e;
            // not a blank, a digit, nor a character of a number or of a Hollerith string (IGES 5.3: + - . D E H)
            auto invalid = [](char c) {
                return detail::is_space(c) || detail::is_digit(c) || std::string_view{"+-.DEHdeh"}.find(c) != std::string_view::npos;
            };
            if (g.param_delim == g.record_delim || invalid(g.param_delim) || invalid(g.record_delim))
                return error(0, "invalid delimiters in the Global section");
            skip();
            if (i >= text.size() || (text[i] != g.param_delim && text[i] != g.record_delim))
                return error(i, "expected a delimiter after field 2 of the Global section");
            std::vector<detail::Token> fields;
            if (text[i] == g.param_delim)
            {
                if (auto e = detail::tokenize(text, g.param_delim, g.record_delim, i + 1, [&](const detail::Token &t) { fields.push_back(t); }))
                    return error(e->first, "Global section: " + e->second);
            }
            // fields 3..26 -> fields[0..23]
            std::optional<IgesError> bad;
            auto field = [&](std::size_t k) -> const detail::Token * { return k - 3 < fields.size() ? &fields[k - 3] : nullptr; };
            auto str = [&](std::size_t k, std::string &out) {
                if (const auto *t = field(k); t && t->kind != ParamKind::Empty)
                {
                    if (t->kind == ParamKind::String)
                        out = t->str;
                    else if (!bad)
                        bad = error(t->start, "Global field " + std::to_string(k) + ": expected a Hollerith string");
                }
            };
            auto integer = [&](std::size_t k, int &out) {
                if (const auto *t = field(k); t && t->kind != ParamKind::Empty)
                {
                    if (t->kind == ParamKind::Integer && t->i >= std::numeric_limits<int>::min() && t->i <= std::numeric_limits<int>::max())
                        out = int(t->i);
                    else if (t->kind == ParamKind::Real && std::nearbyint(t->r) == t->r && std::abs(t->r) < 1e9)
                        out = int(t->r);
                    else if (!bad)
                        bad = error(t->start, "Global field " + std::to_string(k) + ": expected an integer");
                }
            };
            auto real = [&](std::size_t k, double &out) {
                if (const auto *t = field(k); t && t->kind != ParamKind::Empty)
                {
                    if (t->kind == ParamKind::Real)
                        out = t->r;
                    else if (t->kind == ParamKind::Integer)
                        out = double(t->i);
                    else if (!bad)
                        bad = error(t->start, "Global field " + std::to_string(k) + ": expected a real");
                }
            };
            str(3, g.product_id_sender);
            str(4, g.file_name);
            str(5, g.native_system);
            str(6, g.preprocessor_version);
            integer(7, g.integer_bits);
            integer(8, g.single_exponent);
            integer(9, g.single_significance);
            integer(10, g.double_exponent);
            integer(11, g.double_significance);
            str(12, g.product_id_receiver);
            real(13, g.model_scale);
            integer(14, g.units_flag);
            str(15, g.units_name);
            integer(16, g.line_weight_gradations);
            real(17, g.max_line_weight);
            str(18, g.date_generated);
            real(19, g.resolution);
            if (const auto *t = field(20); t && t->kind != ParamKind::Empty)
            {
                double m{};
                real(20, m);
                g.max_coordinate = m;
            }
            str(21, g.author);
            str(22, g.organization);
            integer(23, g.iges_version);
            integer(24, g.drafting_standard);
            str(25, g.date_modified);
            str(26, g.application_protocol);
            if (bad)
                return bad;
            if (!(g.model_scale > 0.))
            {
                warn(g_.front().number, 0, Section::Global, "model scale (Global field 13) not positive: 1 assumed");
                g.model_scale = 1.;
            }
            return std::nullopt;
        }

        std::optional<IgesError> read_directory()
        {
            if (d_.size() % 2 != 0)
                return IgesError{d_.back().number, 1, Section::Directory, "odd number of Directory Entry lines: each entity has two"};
            f_.entities_.reserve(d_.size() / 2);
            for (std::size_t k = 0; k < d_.size(); k += 2)
            {
                const auto &l1 = d_[k], &l2 = d_[k + 1];
                std::optional<IgesError> bad;
                auto field = [&](const Line &l, std::size_t n) -> std::int64_t { // field n of the line (1-based, of 9 or 10)
                    const auto c = cols(l, (n - 1) * 8, 8);
                    const auto v = detail::parse_int(c);
                    if (!v && !bad)
                        bad = IgesError{l.number, (n - 1) * 8 + 1, Section::Directory, "invalid integer '" + std::string(detail::trim(c)) + "' in a Directory Entry field"};
                    return v.value_or(0);
                };
                auto to32 = [&](std::int64_t v, const Line &l, std::size_t n) -> std::int32_t {
                    if (v < std::numeric_limits<std::int32_t>::min() || v > std::numeric_limits<std::int32_t>::max())
                    {
                        if (!bad)
                            bad = IgesError{l.number, (n - 1) * 8 + 1, Section::Directory, "Directory Entry field out of range"};
                        return 0;
                    }
                    return std::int32_t(v);
                };
                auto pointer = [&](std::int64_t v, const Line &l, std::size_t n) -> std::uint32_t {
                    if (v < 0 || v > std::numeric_limits<std::int32_t>::max())
                    {
                        if (!bad)
                            bad = IgesError{l.number, (n - 1) * 8 + 1, Section::Directory, "invalid pointer " + std::to_string(v) + " in a Directory Entry"};
                        return 0;
                    }
                    return std::uint32_t(v);
                };
                DirectoryEntry de;
                de.de = std::uint32_t(k + 1);
                de.line = l1.number;
                de.type = to32(field(l1, 1), l1, 1);
                de.param_start = pointer(field(l1, 2), l1, 2);
                de.structure = to32(field(l1, 3), l1, 3);
                de.line_font = to32(field(l1, 4), l1, 4);
                de.level = to32(field(l1, 5), l1, 5);
                de.view = to32(field(l1, 6), l1, 6);
                de.transform = pointer(field(l1, 7), l1, 7);
                de.label_display = to32(field(l1, 8), l1, 8);
                {
                    // status: 4 pairs of digits, blanks read as 0
                    const auto st = cols(l1, 64, 8);
                    std::uint8_t v[4]{};
                    for (std::size_t j = 0; j < 8; ++j)
                    {
                        const char c = j < st.size() ? st[j] : ' ';
                        if (c == ' ')
                            continue;
                        if (!detail::is_digit(c))
                        {
                            warn(l1.number, 65 + j, Section::Directory, "invalid status number '" + std::string(st) + "': 0 assumed");
                            std::ranges::fill(v, 0);
                            break;
                        }
                        v[j / 2] = std::uint8_t(v[j / 2] + (c - '0') * (j % 2 == 0 ? 10 : 1));
                    }
                    de.blank = v[0], de.subordinate = v[1], de.use = v[2], de.hierarchy = v[3];
                }
                if (const auto type2 = field(l2, 1); !bad && type2 != de.type)
                    warn(l2.number, 1, Section::Directory, "entity type " + std::to_string(type2) + " differs from " + std::to_string(de.type) + " on the first line");
                de.line_weight = to32(field(l2, 2), l2, 2);
                de.color = to32(field(l2, 3), l2, 3);
                de.param_lines = pointer(field(l2, 4), l2, 4);
                de.form = to32(field(l2, 5), l2, 5);
                de.label = std::string(detail::trim(cols(l2, 56, 8)));
                de.subscript = to32(field(l2, 9), l2, 9);
                if (bad)
                    return bad;
                f_.entities_.push_back({std::move(de)});
            }
            return std::nullopt;
        }

        void read_parameters()
        {
            const auto &g = f_.global_;
            f_.p_lines_.reserve(p_.size());
            for (const auto &l : p_)
                f_.p_lines_.push_back(l.number);
            f_.params_.reserve(p_.size() * 4);
            std::string text;
            // P lines already taken: first line -> {last line, DE}. Each P line belongs to one entity: a range
            // that overlaps a previous one is refused, which bounds the text read to the size of the section
            // (overlapping ranges, 30 000 entities on 60 000 lines, would make the reading quadratic).
            std::map<std::uint32_t, std::pair<std::uint32_t, std::uint32_t>> taken;
            for (std::uint32_t idx = 0; idx < f_.entities_.size(); ++idx)
            {
                auto &e = f_.entities_[idx];
                const auto &de = e.de;
                e.first = std::uint32_t(f_.params_.size());
                if (de.param_start == 0 || de.param_lines == 0)
                {
                    // a null entity (type 0) may have no parameters
                    if (de.type != 0)
                        e.error = "no parameter data";
                    continue;
                }
                if (de.param_start > p_.size() || de.param_lines > p_.size() - de.param_start + 1)
                {
                    e.error = "parameter data lines " + std::to_string(de.param_start) + " to " + std::to_string(std::uint64_t(de.param_start) + de.param_lines - 1) +
                              " beyond the " + std::to_string(p_.size()) + " lines of the Parameter Data section (truncated file?)";
                    continue;
                }
                const std::uint32_t last = de.param_start + de.param_lines - 1;
                if (auto next = taken.upper_bound(de.param_start);
                    (next != taken.end() && next->first <= last) || (next != taken.begin() && std::prev(next)->second.first >= de.param_start))
                {
                    const auto &other = (next != taken.end() && next->first <= last) ? next->second : std::prev(next)->second;
                    e.error = "parameter data lines " + std::to_string(de.param_start) + " to " + std::to_string(last) +
                              " overlap those of directory entry " + std::to_string(other.second);
                    continue;
                }
                taken.emplace(de.param_start, std::pair{last, de.de});
                e.p_line = p_[de.param_start - 1].number;
                text.clear();
                bool back_warned = false;
                for (std::size_t k = de.param_start - 1; k < de.param_start - 1 + de.param_lines; ++k)
                {
                    const auto c = cols(p_[k], 0, 64);
                    text += c;
                    text.append(64 - c.size(), ' ');
                    if (const auto back = detail::parse_int(cols(p_[k], 65, 7)); !back_warned && back != std::int64_t(de.de))
                    {
                        warn(p_[k].number, 66, Section::Parameter, "parameter line points back to directory entry " + std::string(detail::trim(cols(p_[k], 65, 7))) +
                                                                    " instead of " + std::to_string(de.de));
                        back_warned = true;
                    }
                }
                bool first = true;
                std::size_t count = 0;
                std::string error;
                const auto err = detail::tokenize(text, g.param_delim, g.record_delim, 0, [&](const detail::Token &t) {
                    if (first)
                    {
                        first = false;
                        if (t.kind != ParamKind::Integer || t.i != de.type)
                            error = "first parameter is not the entity type " + std::to_string(de.type);
                        return;
                    }
                    detail::Param p;
                    p.kind = t.kind;
                    p.offset = std::uint32_t(t.start);
                    switch (t.kind)
                    {
                    case ParamKind::Integer: p.v.i = t.i; break;
                    case ParamKind::Real: p.v.r = t.r; break;
                    case ParamKind::String:
                        p.v.str[0] = std::uint32_t(f_.chars_.size());
                        p.v.str[1] = std::uint32_t(t.str.size());
                        f_.chars_ += t.str;
                        break;
                    case ParamKind::Empty: break;
                    }
                    f_.params_.push_back(p);
                    ++count;
                });
                if (err)
                {
                    const auto line = (de.param_start - 1) + err->first / 64;
                    error = "line " + std::to_string(line < p_.size() ? p_[line].number : e.p_line) + ", column " + std::to_string(err->first % 64 + 1) + ": " + err->second;
                }
                if (!error.empty())
                {
                    f_.params_.resize(e.first);
                    e.error = std::move(error);
                    continue;
                }
                e.count = std::uint32_t(count);
            }
        }

        void read_terminate()
        {
            if (t_.empty())
            {
                warn(0, 0, Section::Terminate, "missing Terminate section");
                return;
            }
            const auto &l = t_.front();
            constexpr char letters[] = {'S', 'G', 'D', 'P'};
            const std::size_t counts[] = {s_.size(), g_.size(), d_.size(), p_.size()};
            for (std::size_t k = 0; k < 4; ++k)
            {
                const auto c = cols(l, k * 8, 8);
                const auto n = c.empty() ? std::nullopt : detail::parse_int(c.substr(1));
                if (c.empty() || c[0] != letters[k] || !n)
                {
                    warn(l.number, k * 8 + 1, Section::Terminate, "unreadable Terminate section");
                    return;
                }
                if (std::size_t(*n) != counts[k])
                    warn(l.number, k * 8 + 1, Section::Terminate, std::string("the Terminate section counts ") + std::to_string(*n) + " " + letters[k] + " lines, the file has " +
                                                                    std::to_string(counts[k]));
            }
        }

    public:
        explicit IgesParser(std::string_view text) : text_{text} {}

        std::expected<IgesFile, IgesError> run()
        {
            if (auto e = split())
                return Err(*e);
            if (s_.empty() && g_.empty() && d_.empty())
                return Err(IgesError{1, 1, Section::Start, "not an IGES file: no Start, Global or Directory Entry section"});
            check_sequence(s_, Section::Start);
            check_sequence(g_, Section::Global);
            check_sequence(d_, Section::Directory);
            check_sequence(p_, Section::Parameter);
            if (auto e = read_start())
                return Err(*e);
            if (auto e = read_global())
                return Err(*e);
            if (auto e = read_directory())
                return Err(*e);
            read_parameters();
            read_terminate();
            return std::move(f_);
        }
    };

    /// Parses the text of an IGES file (ASCII fixed-line form).
    [[nodiscard]] inline auto parse_iges(std::string_view text) -> std::expected<IgesFile, IgesError>
    {
        return IgesParser{text}.run();
    }

    /// Reads and parses an IGES file.
    [[nodiscard]] inline auto read_iges_text_file(const std::filesystem::path &file) -> std::expected<IgesFile, IgesError>
    {
        const auto text = gbs::read_text(file);
        if (!text)
            return std::unexpected(IgesError{0, 0, Section::Start, "cannot open " + gbs::utf8_string(file)});
        return parse_iges(*text);
    }
} // namespace gbs::iges
