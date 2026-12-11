#include "ogn/fm/fm_index.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

void check(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}

template <typename F>
void expect_invalid(F f) {
  try {
    f();
  } catch (const std::invalid_argument &) {
    return;
  }
  throw std::runtime_error("invalid FM input accepted");
}

void check_alphabet() {
  for (auto builder : {ogn::fm::build, ogn::fm::build_cpu}) {
    const auto fm = builder("ACGT$", 2);
    check(ogn::fm::locate(fm, "T$") == std::vector<int>{3}, "terminal query");
    check(ogn::fm::locate(fm, "$") == std::vector<int>{4}, "sentinel suffix");
    auto reject_query = [&](const std::string &query) {
      expect_invalid([&] { ogn::fm::backward_search(fm, query); });
      expect_invalid([&] { ogn::fm::locate(fm, query); });
      expect_invalid([&] { ogn::fm::locate_first(fm, query); });
    };
    for (const char *bad : {"$A", "T$A", "$$", "N", "NCCCCCC"})
      reject_query(bad);
    for (int code = 0; code < 256; ++code) {
      const char byte = static_cast<char>(code);
      if (std::string_view("$ACGT").find(byte) != std::string_view::npos)
        continue;
      const std::string bad(1, byte);
      expect_invalid([&] { builder("C" + bad + "$", 2); });
      reject_query("C" + bad + "T");
    }
  }
}

std::string random_dna(std::mt19937 &rng, int length) {
  std::string dna(length, 'A');
  for (char &base : dna)
    base = "ACGT"[rng() % 4];
  return dna;
}

void exercise(const std::string &text, int rate, std::mt19937 &rng) {
  using namespace ogn::fm;
  const auto dense = build(text, rate);
  const auto compact = build_cpu(text, rate);
  check(dense.has_dense_occ() && !compact.has_dense_occ() && compact.occ.empty(),
        "unexpected rank representation");
  check(dense.C == compact.C && dense.bwt == compact.bwt &&
            dense.suffix_array == compact.suffix_array &&
            dense.occ_ckpt == compact.occ_ckpt, "different shared fields");

  // Verify every dense prefix and populated checkpoint independently.
  const std::string alphabet = "$ACGT";
  std::array<int, 5> counts{};
  for (std::size_t i = 0; i <= text.size(); ++i) {
    if (i > 0)
      ++counts.at(alphabet.find(dense.bwt.at(i - 1)));
    for (int a = 0; a < 5; ++a) {
      check(dense.occ.at(a).at(i) == counts[a], "bad FMIX rank");
      if (i % rate == 0)
        check(compact.occ_ckpt.at(a).at(i / rate) == counts[a],
              "bad checkpoint rank");
    }
  }

  const auto bases = text.size() - 1;
  std::vector<std::string> patterns = {"", "$", "A", "C", "T", "G", "AC",
                                       "GT", "TAC", "GTA", text, "AAAAAA"};
  for (int i = 0; i < 40; ++i) {
    const int len = 1 + rng() % 19;
    if (i % 2 && bases) {
      const auto pos = rng() % bases;
      patterns.push_back(text.substr(pos, std::min<std::size_t>(len, bases - pos)));
    } else {
      patterns.push_back(random_dna(rng, len));
    }
  }
  for (const auto &q : patterns) {
    std::vector<int> expected;
    for (const auto pos : dense.suffix_array)
      if (text.compare(pos, q.size(), q) == 0)
        expected.push_back(pos);

    check(backward_search(dense, q) == backward_search(compact, q),
          "dense and compact intervals differ");
    for (const auto *fm : {&dense, &compact}) {
      check(locate(*fm, q) == expected, "incorrect locations or ordering");
      check(locate_first(*fm, q) == (expected.empty() ? -1 : expected.front()),
            "incorrect first location");
    }
  }
}
} // namespace

int main() {
  check_alphabet();
  std::mt19937 rng(0x464d);
  for (int rate : {1, 2, 3, 4, 16, 31, 64, 257}) {
    exercise("$", rate, rng);
    exercise("ACGTACGT$", rate, rng);
    exercise(std::string(256, 'A') + '$', rate, rng);
    for (int length : {1, 2, 15, 16, 17, 62, 63, 64, 65, 191})
      exercise(random_dna(rng, length) + '$', rate, rng);
  }
  for (auto builder : {ogn::fm::build, ogn::fm::build_cpu}) {
    for (const char *bad : {"", "ACGT", "$A$", "A$$"}) {
      try {
        builder(bad, 32);
        return 1;
      } catch (const std::runtime_error &) {
      }
    }
    for (int invalid : {-1, 0}) {
      try {
        builder("AC$", invalid);
        return 2;
      } catch (const std::invalid_argument &) {
      }
    }
  }
  auto malformed = ogn::fm::build("ACGT$");
  malformed.occ[4].pop_back();
  check(!malformed.has_dense_occ(), "truncated row accepted for FMIX");
  std::cout << "FM parity passed (104 fixtures, 5408 queries)\n";
}
