// What a gene looks like in this sample, learned from its own contigs: no reference, no gene finder, no table of any organism.
//
// One hidden Markov chain over the letters of a text, read from left to right on one strand only. Its states: between genes; the three places of a codon of a
// gene that runs to the right; the same of one that runs to the left; the three letters of a stop codon and of a start codon, for either direction. A letter
// inside a gene depends on the five before it and on its place in the codon, so the chain knows which codons, and which pairs of codons, this organism
// uses. A gene may go on behind a stop codon (a broken gene) and may slip by a letter (a broken gene, or an error of the assembly): how often either
// happens is learned like everything else.
//
// A sample may hold many organisms, so there can be several kinds of gene, each with its own letters. The kinds are found by the texts alone.
//
// A stop codon is one where genes end. TAA, TAG and TGA are where the learning starts; a codon of the three behind which the genes of a kind go on more
// often than they end is no stop there but an amino acid (TGA in Mycoplasma), and that kind is learned again without it.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ts {
namespace genes {

using Text = std::vector<uint8_t>;           // 0 A, 1 C, 2 G, 3 T, 4 not known
Text coded(const std::string& s, size_t from = 0, size_t length = std::string::npos);
Text turned(const Text& t);                  // the other strand

constexpr int kOrder = 5;                    // letters before one on which it depends
constexpr size_t kStates = 19;

// Which of the three makes a stop: 0 TAA, 1 TAG, 2 TGA; -1 for all other codons.
int stopCodon(uint8_t a, uint8_t b, uint8_t c);

struct Piece { size_t text = 0, from = 0, length = 0; };      // of one of the texts that teach

struct Settings {
    int kinds = 1;                           // at most; one that no text wants is dropped
    int rounds = 5;                          // the letters of a gene settle in four
    // As many letters as the shorter word before a letter is worth beside the counts of the longer one. Not learned: from 100 to 3,000 a held-out
    // letter is told equally well (metagenome of 28 Mb in 24 kinds: 0.147 to 0.156 bits; isolate: 0.218 and 0.219 bits).
    double smoothing = 1000;
};

struct Answer {
    double log = 0;                          // ln P(text)
    double stop = 0;                         // the chance that the first letter of the variant belongs to a stop codon at which a gene ends or goes on
    double gene = 0;                         // ... that it lies in a gene
};

class Model {
public:
    Model() = default;
    // Each piece belongs to one kind. The result does not depend on the number of threads.
    static Model learn(const std::vector<std::string>& texts, const std::vector<Piece>& pieces, const Settings& settings, int threads);
    bool learned() const { return !kinds_.empty(); }
    size_t kinds() const { return kinds_.size(); }
    size_t recoded() const;                  // kinds in which one of the three codons is no stop
    // The same stretch with each of the variants in it. `behind` may be empty.
    std::vector<Answer> weigh(const Text& before, const std::vector<Text>& variants, const Text& behind) const;
    double goesOn() const;                   // how often a gene goes on behind a stop codon
private:
    struct Kind {
        double share = 1;                    // of the letters
        std::array<bool, 3> stops{{true, true, true}};
        std::vector<double> count;           // [class of state][five letters before][letter]
        std::array<std::vector<float>, kOrder + 1> chance;     // by letters known before this one
    };
    using State = std::array<double, kStates>;
    struct Learned;                          // what the texts say of a model
    void settle(Kind& k) const;              // chance from count
    void emit(const Kind& k, const Text& t, size_t at, State& e) const;
    double forward(const State& from, const State& e, State& to) const;    // what the states were divided by
    double back(const State& from, const State& e, State& to) const;
    double run(const Kind& k, const Text& t, std::vector<State>* all, State& last) const;
    void hear(const Kind& k, const Text& t, Learned& into) const;
    void setEdges(const std::vector<double>* counted);
    void setSpecial(const std::array<double, 14>* counted);
    std::vector<Kind> kinds_;
    std::vector<double> edge_;               // by step of the chain
    std::array<double, 14> special_{};       // letters of start and stop codons
    State start_{};
    double smoothing_ = 1000;
};

}  // namespace genes
}  // namespace ts
