#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <string>

#include "IO/ReactionRuleReader.h"

#include "TempPath.h"

using namespace biospring;

namespace
{

// A .react file that lives as long as the test does.
class ReactionFile
{
  public:
    explicit ReactionFile(const std::string & body)
    {
        _path = biospring::tests::temp_path(".react");
        std::ofstream(_path) << body;
    }
    ~ReactionFile() { std::remove(_path.c_str()); }
    const std::string & path() const { return _path; }

  private:
    std::string _path;
};

// A complete, valid peptide bond, which every refusal test below breaks in
// exactly one way.
const char * const COMPLETE = "REACTION peptide_bond\n"
                              "PRE\n"
                              "ATOM     E     C\n"
                              "ATOM     EO    O     E\n"
                              "ATOM     ECA   CA    E\n"
                              "ATOM     N     N\n"
                              "ATOM     NCA   CA    N\n"
                              "SITE     E     EO    ^ECA:75\n"
                              "SITE     N     NCA\n"
                              "PAIR     E     N\n"
                              "DISTANCE 3.0\n"
                              "WEIGHT   0.80\n"
                              "DWELL    800\n"
                              "FREE     N\n"
                              "POST\n"
                              "LENGTH   E     N     1.329\n"
                              "ANGLE    ECA   E     N     116.2\n"
                              "TORSION  ECA   E     N     NCA   180.0\n"
                              "MESH     E     EO    ECA   N     NCA\n"
                              "SLEEP    OXT   O3'\n"
                              "RAMP     200\n";

} // namespace

// Everything a reaction declares, read back.
TEST(ReactionRuleReader, ReadsBothTemplatesOfACompleteReaction)
{
    ReactionFile file(std::string("# a comment, and a blank line\n\n") + COMPLETE);
    io::ReactionRuleReader reader(file.path());
    reader.read();

    ASSERT_EQ(reader.rules().size(), 1u);
    const io::ReactionRule & r = reader.rules()[0];
    EXPECT_EQ(r.name, "peptide_bond");

    ASSERT_EQ(r.atoms.size(), 5u);
    EXPECT_EQ(r.atoms[0].label, "E");
    EXPECT_EQ(r.atoms[0].name, "C");
    EXPECT_TRUE(r.atoms[0].pivot.empty()) << "a pivot atom is its own pivot";
    EXPECT_EQ(r.atoms[1].pivot, "E") << "EO is bound to E's residue";
    EXPECT_EQ(r.atoms[4].pivot, "N") << "and NCA to N's, which is what tells the two CA apart";

    ASSERT_EQ(r.sites.size(), 2u);
    EXPECT_EQ(r.sites[0].antecedent, "EO");
    EXPECT_EQ(r.sites[0].antecedent2, "ECA");
    EXPECT_NEAR(r.sites[0].lobeAngle, 75.0f, 1e-4f);
    EXPECT_TRUE(r.sites[1].antecedent2.empty()) << "a lone pair needs no plane";

    EXPECT_EQ(r.pairFirst, "E");
    EXPECT_EQ(r.pairSecond, "N");
    EXPECT_NEAR(r.distance, 3.0f, 1e-4f);
    EXPECT_NEAR(r.weight, 0.80f, 1e-4f);
    EXPECT_EQ(r.dwell, 800u);
    ASSERT_EQ(r.freeLabels.size(), 1u);
    EXPECT_EQ(r.freeLabels[0], "N");

    ASSERT_EQ(r.internals.size(), 3u);
    EXPECT_EQ(r.internals[0].label.size(), 2u) << "LENGTH spans two labels";
    EXPECT_NEAR(r.internals[0].value, 1.329f, 1e-4f);
    EXPECT_EQ(r.internals[1].label.size(), 3u) << "ANGLE spans three";
    EXPECT_EQ(r.internals[2].label.size(), 4u) << "TORSION spans four";
    EXPECT_NEAR(r.internals[2].value, 180.0f, 1e-4f);

    EXPECT_EQ(r.mesh.size(), 5u);
    ASSERT_EQ(r.sleep.size(), 2u);
    EXPECT_EQ(r.sleep[1], "O3'");
    EXPECT_EQ(r.ramp, 200u);
    EXPECT_EQ(r.energy, 0.0) << "this reaction delivers what its product geometry stores, and declares nothing";
}

// A file may carry several reactions; reaction.group picks one.
TEST(ReactionRuleReader, PicksOneReactionOutOfSeveralByName)
{
    ReactionFile file(std::string(COMPLETE) + "REACTION ester\n"
                                              "PRE\n"
                                              "ATOM     C2    C\n"
                                              "ATOM     O2    O     C2\n"
                                              "SITE     C2    O2\n"
                                              "SITE     O2    C2\n"
                                              "PAIR     C2    O2\n"
                                              "DISTANCE 2.5\n"
                                              "POST\n"
                                              "MESH     C2    O2\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();

    ASSERT_EQ(reader.rules().size(), 2u);
    ASSERT_NE(reader.rule("ester"), nullptr);
    EXPECT_NEAR(reader.rule("ester")->distance, 2.5f, 1e-4f);
    EXPECT_EQ(reader.rule("amide"), nullptr) << "a name the file does not carry resolves to nothing";
}

// ============================================================================
// THE REFUSALS
// ============================================================================
//
// Each breaks COMPLETE in one way. They matter because every one of them, left
// to run, produces a simulation that WORKS and is wrong: the symptom arrives
// thousands of steps later as a number that looks plausible.

// THE .psite's TRAP. Its angular factor was skipped when a site was absent, and
// a factor that can only reduce a score, skipped, passes the end: a table
// missing one line made that residue's bonds form MORE readily than a declared
// one, and reported nothing.
TEST(ReactionRuleReader, RefusesAWeightedPairEndWithNoSite)
{
    std::string body(COMPLETE);
    const std::string site = "SITE     N     NCA\n";
    ASSERT_NE(body.find(site), std::string::npos);
    body.erase(body.find(site), site.size());

    ReactionFile file(body);
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "cannot be weighed");
}

// The honest complement: with the criterion off there is nothing to weigh, so
// the same file is accepted. Otherwise the refusal above would just be a new
// way to be wrong.
TEST(ReactionRuleReader, AcceptsAMissingSiteWhenNoWeightIsAsked)
{
    std::string body(COMPLETE);
    for (const std::string & cut : {std::string("SITE     N     NCA\n"), std::string("WEIGHT   0.80\n")})
        body.erase(body.find(cut), cut.size());

    ReactionFile file(body);
    io::ReactionRuleReader reader(file.path());
    reader.read();
    EXPECT_NEAR(reader.rules()[0].weight, 0.0f, 1e-6f);
}

TEST(ReactionRuleReader, RefusesALabelNoAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nSITE E EO\nPAIR E N\nPOST\nMESH E E\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which no ATOM declares");
}

TEST(ReactionRuleReader, RefusesAPivotNoEarlierAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM EO O Z\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "names pivot 'Z'");
}

TEST(ReactionRuleReader, RefusesADuplicateLabel)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM E N\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "is declared twice");
}

// A consequence read as a condition, or the reverse: the section is part of the
// grammar, not a comment.
TEST(ReactionRuleReader, RefusesAConsequenceInThePreTemplate)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nMESH E E\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "belongs in POST");
}

TEST(ReactionRuleReader, RefusesAConditionInThePostTemplate)
{
    ReactionFile file("REACTION r\nPOST\nATOM E C\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "belongs in PRE");
}

TEST(ReactionRuleReader, RefusesARecordBeforeAnyTemplate)
{
    ReactionFile file("REACTION r\nATOM E C\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "before any PRE or POST");
}

TEST(ReactionRuleReader, RefusesARecordBeforeAnyReaction)
{
    ReactionFile file("PRE\nATOM E C\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "before any REACTION");
}

TEST(ReactionRuleReader, RefusesAReactionDeclaredTwice)
{
    ReactionFile file(std::string(COMPLETE) + COMPLETE);
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "declared twice");
}

TEST(ReactionRuleReader, RefusesAReactionThatMeasuresNoApproach)
{
    std::string body(COMPLETE);
    const std::string pair = "PAIR     E     N\n";
    body.erase(body.find(pair), pair.size());

    ReactionFile file(body);
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "names no PAIR");
}

// An energy with nothing to put it in. ENERGY scales a STROKE's targets and
// must NEVER scale a MESH: a mesh's rest lengths are built from the internal
// coordinates, and scaling them makes its pairwise distances unrealisable by
// any arrangement of its atoms -- measured once at 17.3 degrees off trans, with
// the six atoms 0.195 A off coplanar.
TEST(ReactionRuleReader, RefusesAnEnergyWithNoStrokeToPutItIn)
{
    ReactionFile file(std::string(COMPLETE) + "ENERGY -92.9\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "no STROKE to put it in");
}

// And accepts it when there IS one, which is the whole point of the separation.
TEST(ReactionRuleReader, AcceptsAnEnergyOnAStroke)
{
    ReactionFile file(std::string(COMPLETE) + "STROKE ECA NCA 4.20\nENERGY 50.0\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();

    const io::ReactionRule & r = reader.rules()[0];
    ASSERT_EQ(r.stroke.size(), 1u);
    EXPECT_NEAR(r.stroke[0].rest, 4.20f, 1e-4f);
    EXPECT_NEAR(r.energy, 50.0, 1e-9);
    EXPECT_FALSE(r.mesh.empty()) << "the mesh is still there, and ENERGY does not touch it";
}

TEST(ReactionRuleReader, RefusesAReactionWhereNothingBecomesTrue)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nRAMP 10\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "nothing becomes true");
}

TEST(ReactionRuleReader, RefusesAWeightOutsideItsRange)
{
    std::string body(COMPLETE);
    const std::string w = "WEIGHT   0.80\n";
    body.replace(body.find(w), w.size(), "WEIGHT   1.40\n");

    ReactionFile file(body);
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "factor in .0, 1.");
}

TEST(ReactionRuleReader, RefusesAnUnknownRecord)
{
    ReactionFile file("REACTION r\nPRE\nCATALYST E\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "unknown record");
}

// THE FILE WE SHIP PASSES THE READER WE SHIP. Copied into the test data at
// configure time from data/reducerules/, not duplicated, so the two cannot
// drift -- and so that a record added to the shipped templates without a
// grammar to read it fails here rather than at somebody's step 0.
TEST(ReactionRuleReader, ReadsTheShippedPeptideBondTemplates)
{
    io::ReactionRuleReader reader("data/ProteinPeptideBond.react");
    reader.read();

    ASSERT_EQ(reader.rules().size(), 1u);
    const io::ReactionRule * r = reader.rule("peptide_bond");
    ASSERT_NE(r, nullptr);

    EXPECT_EQ(r->atoms.size(), 6u) << "the peptide plane's six atoms";
    EXPECT_EQ(r->sites.size(), 2u) << "one site per end of the PAIR, both required by WEIGHT";
    EXPECT_EQ(r->mesh.size(), 6u);
    EXPECT_EQ(r->internals.size(), 4u) << "C-N, two angles and omega: the bond's own coordinates and nothing else";
    EXPECT_TRUE(r->stroke.empty()) << "this reaction delivers what its product geometry stores";
    EXPECT_EQ(r->energy, 0.0);

    // The three numbers the product is built from, Engh & Huber (1991).
    EXPECT_NEAR(r->internals[0].value, 1.329f, 1e-4f) << "C-N in A";
    EXPECT_NEAR(r->internals[1].value, 116.2f, 1e-4f) << "CA-C-N in deg";
    EXPECT_NEAR(r->internals[2].value, 121.7f, 1e-4f) << "C-N-CA in deg";
    EXPECT_NEAR(r->internals[3].value, 180.0f, 1e-4f) << "omega: trans";
}

// AND THE OTHER SHIPPED TEMPLATE, whose point is that the format carries a
// chemistry it was not shaped around: an in-line attack at a phosphorus, where
// the carbonyl's face approach would be wrong.
TEST(ReactionRuleReader, ReadsTheShippedNucleotideHydrolysisTemplates)
{
    io::ReactionRuleReader reader("data/NucleotideHydrolysis.react");
    reader.read();

    const io::ReactionRule * r = reader.rule("ntp_hydrolysis");
    ASSERT_NE(r, nullptr);

    EXPECT_EQ(r->pairFirst, "PG") << "the gamma phosphorus is attacked";
    EXPECT_EQ(r->pairSecond, "W") << "by a water already in the network";
    ASSERT_EQ(r->sites.size(), 2u);

    // THE DIFFERENCE FROM A CARBONYL, pinned: no plane on the phosphorus. A
    // carbonyl carbon is attacked on a face, off the (C, O, CA) plane, because
    // that is where its pi* lobe is. A phosphorus has none: the attack is
    // apical, straight down the axis of the bond that breaks, so the antecedent
    // alone is the whole geometry.
    EXPECT_TRUE(r->sites[0].antecedent2.empty()) << "a '^' plane here would be the wrong chemistry";
    EXPECT_EQ(r->sites[0].antecedent, "O3B") << "the base direction is opposite the bond that breaks";

    // THE BRIDGE STAYS, so it is a BREAK and not a SLEEP. O3B does not leave the
    // system: it remains on the beta phosphorus and becomes GDP's terminal
    // oxygen, and only the PG-O3B bond is let go of. Declared as SLEEP on Ras
    // this released the oxygen from all EIGHT of its springs, PB included.
    EXPECT_TRUE(r->sleep.empty()) << "a bridging oxygen is not a leaving group";
    ASSERT_EQ(r->breaks.size(), 1u);
    EXPECT_EQ(r->breaks[0].first, "PG");
    EXPECT_EQ(r->breaks[0].second, "O3B");

    EXPECT_NEAR(r->internals[0].value, 1.61f, 1e-4f) << "the new P-O in A";
    EXPECT_TRUE(r->stroke.empty());
}

// A NAME IS NOT ALWAYS ENOUGH, and RESIDUE is how a template says so. Ras in
// 1QRA carries 389 atoms called "O" -- 223 waters and 166 backbone carbonyls --
// and exactly one water attacks its gamma phosphorus.
TEST(ReactionRuleReader, ReadsAResidueQualifierOnALabel)
{
    ReactionFile file("REACTION hydrolysis\n"
                      "PRE\n"
                      "ATOM     PG   PG\n"
                      "ATOM     W    O\n"
                      "RESIDUE  W    HOH\n"
                      "PAIR     PG   W\n"
                      "DISTANCE 4.0\n"
                      "POST\n"
                      "MESH     PG   W\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();

    const io::ReactionRule * r = reader.rule("hydrolysis");
    ASSERT_NE(r, nullptr);
    ASSERT_EQ(r->atoms.size(), 2u);
    EXPECT_TRUE(r->atoms[0].residue.empty()) << "a phosphorus needs no qualifier: only GTP has a PG";
    EXPECT_EQ(r->atoms[1].residue, "HOH") << "the attacking oxygen has to be a water's";
}

TEST(ReactionRuleReader, RefusesAResidueOnALabelNoAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nRESIDUE W HOH\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which no ATOM declares");
}

TEST(ReactionRuleReader, RefusesTwoResiduesOnOneLabel)
{
    ReactionFile file("REACTION r\nPRE\nATOM E O\nRESIDUE E HOH\nRESIDUE E GTP\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "already has a RESIDUE");
}

// BREAK IS NOT SLEEP, and conflating them makes the wrong molecule. SLEEP
// releases its atom from every spring it carries; BREAK releases one named bond
// and leaves the atom where it is. On an NTP hydrolysis the bridging oxygen
// stays on the beta phosphorus and becomes GDP's terminal oxygen -- declared as
// SLEEP it lost all eight of its springs instead of one.
TEST(ReactionRuleReader, ReadsABondToBreakByItsTwoLabels)
{
    ReactionFile file("REACTION hydrolysis\n"
                      "PRE\n"
                      "ATOM     PG   PG\n"
                      "ATOM     O3B  O3B\n"
                      "ATOM     W    O\n"
                      "PAIR     PG   W\n"
                      "DISTANCE 4.0\n"
                      "POST\n"
                      "MESH     PG   W\n"
                      "BREAK    PG   O3B\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();

    const io::ReactionRule * r = reader.rule("hydrolysis");
    ASSERT_NE(r, nullptr);
    ASSERT_EQ(r->breaks.size(), 1u);
    EXPECT_EQ(r->breaks[0].first, "PG");
    EXPECT_EQ(r->breaks[0].second, "O3B");
    EXPECT_TRUE(r->sleep.empty()) << "a bond to break is not a group that leaves";
}

TEST(ReactionRuleReader, RefusesABreakOnALabelNoAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nMESH E N\nBREAK E Z\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which no ATOM declares");
}
