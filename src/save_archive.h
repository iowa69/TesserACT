// How a state is written to a save point and read back (save_point.h).
//
// One description serves for everything: Fields::of(a, x) names the parts of a type once (save_fields.h), and the same lines write them, read them,
// measure them and describe them. So nothing can be written that is not read, or in another order.
//   Describe  the shape: the name and the kind of every part. Its checksum is kept with every section, and a file whose shapes are not those of
//             the engine that reads it is refused. Nobody has to remember to raise a number when a struct gets a new part.
//   Measure   how many bytes it will take, before a file is begun
//   Write, Read
// The parts of a struct are listed by name (TS_PARTS): with one too few or too many it does not compile.
// Numbers are written as they stand in memory, doubles bit by bit. A file is for the kind of machine that wrote it (the head says which).
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace ts { namespace save {

struct Fields;                          // save_fields.h. A class that keeps its parts to itself names it as a friend

// Why a file cannot be written or read; caught where a point is written or read.
struct Failed : std::runtime_error { using std::runtime_error::runtime_error; };

enum class Does { Describe, Measure, Write, Read };

// Where the bytes go to or come from.
class Bytes {
public:
    virtual ~Bytes() = default;
    virtual void put(const void*, size_t) { throw Failed("nothing can be written here"); }
    virtual void get(void*, size_t) { throw Failed("nothing can be read here"); }
    virtual uint64_t left() const { return 0; }        // bytes that can still be read
};

// A text that lives as long as the program, for the parts that are a const char* (names of rules and of stages, which are literals elsewhere).
const char* literal(const std::string& text);

template <class T> struct IsVector : std::false_type {};
template <class T> struct IsVector<std::vector<T>> : std::true_type {};
template <class T> struct IsSet : std::false_type {};
template <class T> struct IsSet<std::set<T>> : std::true_type {};
template <class T> struct IsPair : std::false_type {};
template <class A, class B> struct IsPair<std::pair<A, B>> : std::true_type {};
template <class T> struct IsArray : std::false_type {};
template <class T, size_t N> struct IsArray<std::array<T, N>> : std::true_type {};

template <Does D>
class Archive {
public:
    static constexpr Does does = D;
    explicit Archive(Bytes* bytes = nullptr) : bytes_(bytes) {}

    // One part and its name.
    template <class T> void part(const char* name, T& x) {
        if constexpr (D == Does::Describe) { shape += name; shape += ':'; }
        one(x);
        if constexpr (D == Does::Describe) shape += ';';
    }
    // A block of numbers whose length both sides know.
    template <class T> void block(T* p, size_t n) {
        static_assert(std::is_arithmetic_v<T>, "only numbers are copied as they stand");
        if constexpr (D == Does::Describe) shape += kind<T>();
        else raw(p, n * sizeof(T));
    }

    uint64_t left() const { return bytes_ ? bytes_->left() : 0; }

    std::string shape;                  // Describe
    uint64_t size = 0;                  // Measure

private:
    template <class T> static std::string kind() {
        return (std::is_floating_point_v<T> ? "f" : std::is_signed_v<T> ? "i" : "u") + std::to_string(sizeof(T));
    }
    void raw(void* p, size_t n) {
        if constexpr (D == Does::Measure) size += n;
        else if constexpr (D == Does::Write) { if (n) bytes_->put(p, n); }
        else if constexpr (D == Does::Read) { if (n) bytes_->get(p, n); }
        else { (void)p; (void)n; }
    }
    // How many follow. A number from a file is held against what is left of it before memory is asked for.
    size_t count(size_t n, size_t least) {
        uint64_t x = n;
        raw(&x, sizeof(x));
        if constexpr (D == Does::Read) if (least && x > bytes_->left() / least) throw Failed("a list is longer than its section");
        return static_cast<size_t>(x);
    }
    template <class T> void one(T& x) {
        static_assert(!std::is_const_v<T> || D != Does::Read, "a constant cannot be read");
        using V = std::remove_cv_t<T>;
        V& v = const_cast<V&>(x);
        if constexpr (std::is_same_v<V, bool>) {
            uint8_t b = v ? 1 : 0;
            if constexpr (D == Does::Describe) shape += "b"; else raw(&b, 1);
            if constexpr (D == Does::Read) v = b != 0;
        } else if constexpr (std::is_enum_v<V>) {
            int64_t n = static_cast<int64_t>(v);
            if constexpr (D == Does::Describe) shape += "e"; else raw(&n, sizeof(n));
            if constexpr (D == Does::Read) v = static_cast<V>(n);
        } else if constexpr (std::is_arithmetic_v<V>) {
            block(&v, 1);
        } else if constexpr (std::is_same_v<V, std::string>) {
            if constexpr (D == Does::Describe) shape += "s";
            else {
                const size_t n = count(v.size(), 1);
                if constexpr (D == Does::Read) v.resize(n);
                raw(v.data(), n);
            }
        } else if constexpr (std::is_same_v<V, const char*>) {
            if constexpr (D == Does::Describe) shape += "c";
            else {
                bool there = v != nullptr;
                std::string text = there ? v : "";
                one(there); one(text);
                if constexpr (D == Does::Read) v = there ? literal(text) : nullptr;
            }
        } else if constexpr (IsVector<V>::value) {
            using E = typename V::value_type;
            static_assert(!std::is_same_v<E, bool>, "use std::vector<char>");
            if constexpr (D == Does::Describe) { E e{}; shape += "["; one(e); shape += "]"; }
            else {
                const size_t n = count(v.size(), std::is_arithmetic_v<E> ? sizeof(E) : 1);
                if constexpr (D == Does::Read) { V().swap(v); v.resize(n); }
                if constexpr (std::is_arithmetic_v<E>) raw(v.data(), n * sizeof(E));
                else for (E& e : v) one(e);
            }
        } else if constexpr (IsSet<V>::value) {
            using E = typename V::value_type;
            if constexpr (D == Does::Describe) { E e{}; shape += "<"; one(e); shape += ">"; }
            else {
                size_t n = count(v.size(), 1);
                if constexpr (D == Does::Read) { v.clear(); for (; n; --n) { E e{}; one(e); v.insert(v.end(), std::move(e)); } }
                else for (const E& e : v) { E c = e; one(c); }
            }
        } else if constexpr (IsPair<V>::value) {
            if constexpr (D == Does::Describe) shape += "(";
            one(v.first); one(v.second);
            if constexpr (D == Does::Describe) shape += ")";
        } else if constexpr (std::is_array_v<V> || IsArray<V>::value) {
            if constexpr (D == Does::Describe) shape += "a" + std::to_string(std::size(v)) + ":";
            for (auto& e : v) { one(e); if constexpr (D == Does::Describe) break; }
        } else {
            if constexpr (D == Does::Describe) shape += "{";
            parts(v);
            if constexpr (D == Does::Describe) shape += "}";
        }
    }
    template <class V, class F = Fields> void parts(V& v) { F::of(*this, v); }     // F: looked up when it is used, so that this file needs no list

    Bytes* bytes_;
};

// TS_PARTS(a, x, (first)(second)(third)): the parts of `x`, all of them. The binding is there for the compiler alone, which counts them: with a
// part too few or too many in the list it stops. Written is every part by its own name, so that two parts of the struct may change places.
#define TS_END2(...) __VA_ARGS__##_END           // the last word of a list that has been gone through is the name of the next step: it ends there
#define TS_END(...) TS_END2(__VA_ARGS__)
#define TS_NAMES1(part) part TS_NAMES2
#define TS_NAMES2(part) , part TS_NAMES3
#define TS_NAMES3(part) , part TS_NAMES2
#define TS_NAMES1_END
#define TS_NAMES2_END
#define TS_NAMES3_END
#define TS_EACH1(name) ar_.part(#name, x_.name); TS_EACH2
#define TS_EACH2(name) ar_.part(#name, x_.name); TS_EACH1
#define TS_EACH1_END
#define TS_EACH2_END
#define TS_COUNTED(x, list) do { [[maybe_unused]] auto& [TS_END(TS_NAMES1 list)] = x; } while (false)
#define TS_PARTS(a, x, list) TS_COUNTED(x, list); TS_THINGS(a, x, list)
// The same without the count, where one part has to be treated in another way.
#define TS_THINGS(a, x, list)                                                                \
    do {                                                                                     \
        auto& ar_ = a;                                                                       \
        auto& x_ = x;                                                                        \
        TS_END(TS_EACH1 list)                                                         \
    } while (false)

}}  // namespace ts::save
