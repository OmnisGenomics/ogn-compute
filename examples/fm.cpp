#include <ogn/fm/fm_index.hpp>

#include <iostream>
#include <stdexcept>
#include <vector>

int main() {
  // The builder requires a single terminal '$'. Queries use DNA symbols.
  const auto index = ogn::fm::build_cpu("ACGTACGT$", 4);
  const auto [lo, hi] = ogn::fm::backward_search(index, "ACG");
  const auto hits = ogn::fm::locate(index, "ACG");

  // "ACGT$" sorts before "ACGTACGT$", so position 4 is returned first.
  if (hi - lo != 2 || hits != std::vector<int>{4, 0} ||
      ogn::fm::locate_first(index, "ACG") != 4 ||
      ogn::fm::locate_first(index, "TAA") != -1) {
    std::cerr << "Unexpected FM-index result\n";
    return 1;
  }
  try {
    // Unsupported symbols must be distinguished from a missing substring.
    (void)ogn::fm::locate_first(index, "N");
    std::cerr << "Unexpected acceptance of an ambiguous query\n";
    return 1;
  } catch (const std::invalid_argument &) {
    // Expected for a noncanonical base.
  }
  std::cout << "occurrences=" << hi - lo << " positions=" << hits[0] << ','
            << hits[1] << '\n';
}
