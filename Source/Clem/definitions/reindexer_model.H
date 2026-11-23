/**
 * The ordering policy of the splicing (reindexing/): the policies a build can
 * choose in setup.H, and the class of each.
 */
#ifndef CLEM_REINDEXER_MODEL_H
#define CLEM_REINDEXER_MODEL_H

#include "alternating_reindexer.H"
#include "negative_reindexer.H"
#include "positive_reindexer.H"

namespace clem::setup {

// Positive:    Sigma^+, the largest transfer first
// Negative:    Sigma^-, the smallest transfer first
// Alternating: Sigma^- on the even steps, Sigma^+ on the odd ones
enum class Reindexer { Positive, Negative, Alternating };

template <Reindexer R>
struct ReindexerOf;
template <>
struct ReindexerOf<Reindexer::Positive>
{
  using type = clem::PositiveReindexer;
};
template <>
struct ReindexerOf<Reindexer::Negative>
{
  using type = clem::NegativeReindexer;
};
template <>
struct ReindexerOf<Reindexer::Alternating>
{
  using type = clem::AlternatingReindexer;
};

} // namespace clem::setup
#endif
