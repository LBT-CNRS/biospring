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
// ENERGY is what the reaction RELEASES, delivered as strain, so a negative one
// is a different statement entirely: an uphill reaction with nothing to give.
TEST(ReactionRuleReader, RefusesANegativeEnergy)
{
    ReactionFile file(std::string(COMPLETE) + "STROKE ECA NCA 4.20\nENERGY -92.9\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "cannot be negative");
}

TEST(ReactionRuleReader, RefusesAnEnergyWithNothingToPutItIn)
{
    // A five-atom MESH is not somewhere an energy can land: its rest lengths are
    // built from the internal coordinates and scaling them makes its pairwise
    // distances unrealisable. With no STROKE and no BOND either, there is
    // nowhere left.
    ReactionFile file(std::string(COMPLETE) + "ENERGY 92.9\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "nothing to put it in");
}

// A BOND is somewhere it CAN land: the spring is born at the product's rest
// length holding the declared energy, and releases it as it pulls.
TEST(ReactionRuleReader, AcceptsAnEnergyOnABond)
{
    ReactionFile file(std::string(COMPLETE) + "BOND NCA EO 0.98\nENERGY 30.5\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();

    const io::ReactionRule & r = reader.rules()[0];
    ASSERT_EQ(r.bonds.size(), 1u);
    EXPECT_NEAR(r.energy, 30.5, 1e-9);
    EXPECT_TRUE(r.stroke.empty()) << "no stroke is needed to receive an energy any more";
}

// And so is a two-atom MESH with a LENGTH over that same pair, which is what a
// hydrolysis declares.
TEST(ReactionRuleReader, AcceptsAnEnergyOnATwoAtomMeshWithALength)
{
    ReactionFile file("REACTION hydrolysis\nPRE\n"
                      "ATOM     PG    PG\n"
                      "ATOM     O3B   O3B   PG\n"
                      "ATOM     W     O\n"
                      "SITE     PG    O3B\n"
                      "PAIR     PG    W\n"
                      "DISTANCE 4.2\n"
                      "WEIGHT   0.80\n"
                      "DWELL    10\n"
                      "FREEROTOR W\n"
                      "POST\n"
                      "LENGTH   PG    W     1.61\n"
                      "MESH     PG    W\n"
                      "ENERGY   30.5\n"
                      "RAMP     200\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();

    const io::ReactionRule & r = reader.rules()[0];
    EXPECT_NEAR(r.energy, 30.5, 1e-9);
    EXPECT_EQ(r.mesh.size(), 2u);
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

    EXPECT_EQ(r->atoms.size(), 7u) << "the peptide plane's six atoms, and the oxygen the proton leaves for";
    EXPECT_EQ(r->mesh.size(), 6u);
    EXPECT_EQ(r->internals.size(), 4u) << "C-N, two angles and omega: the bond's own coordinates and nothing else";
    EXPECT_TRUE(r->stroke.empty()) << "the energy goes into the bond this makes, not into springs that exist";
    // The RIBOSOMAL transfer, which is what this template is: the ester it
    // leaves behind drives it. -29 kJ/mol for the aminoacyl-tRNA ester against
    // +10 for the peptide bond itself leaves about -19.
    EXPECT_NEAR(r->energy, 19.0, 1e-9) << "the transfer's free energy, without which nothing accounts for the work";

    // ONE SITE, NOT TWO. The gate is the carbonyl's Burgi-Dunitz face and
    // nothing else: 'SITE N NCA' took one antecedent where an amine nitrogen has
    // three substituents, and the direction it produced measured 136.6 degrees
    // from the carbon on an approach -- a factor of exactly 0.0000, which no
    // configuration could clear. A terminal amine also spins about its own C-N
    // bond, so even the right direction would be thermal rather than geometric.
    ASSERT_EQ(r->sites.size(), 1u) << "the carbonyl's face is the whole gate";
    EXPECT_EQ(r->sites[0].label, "E");
    ASSERT_EQ(r->freeRotors.size(), 1u);
    EXPECT_EQ(r->freeRotors[0], "N") << "declared free, so a SITE merely forgotten is still refused";

    // AND THE WATER LEAVES, which is the half that forming a bond does not do.
    // Without it the nitrogen keeps every hydrogen it arrived with and gains the
    // carbonyl carbon: pentavalent, and the amide is not an amide.
    ASSERT_EQ(r->breaks.size(), 1u);
    EXPECT_EQ(r->breaks[0].first, "N");
    EXPECT_EQ(r->breaks[0].second, "NH");
    ASSERT_EQ(r->bonds.size(), 1u);
    EXPECT_EQ(r->bonds[0].first, "NH");
    EXPECT_EQ(r->bonds[0].second, "OXT") << "the proton lands on the oxygen that departs";

    // NO CHARGE RECORDS, and that is measured rather than forgotten: in this
    // force field the amide nitrogen takes four distinct values across the 21
    // residue types shipped, so a literal in a GENERIC template would be right
    // for 16 of them and wrong for five.
    EXPECT_TRUE(r->charges.empty()) << "per-residue charges cannot be a literal here";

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
    ASSERT_EQ(r->sites.size(), 1u);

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
    ASSERT_EQ(r->breaks.size(), 2u);
    EXPECT_EQ(r->breaks[0].first, "PG");
    EXPECT_EQ(r->breaks[0].second, "O3B") << "the scissile bond";
    EXPECT_EQ(r->breaks[1].first, "W");
    EXPECT_EQ(r->breaks[1].second, "WH1") << "and the proton that cannot stay on a phosphate oxygen";

    // THE PROTON HAS TO LAND SOMEWHERE. Without this the product was an
    // aqua-phosphate, +0.4170 e heavy, and the engine computed every Coulomb
    // interaction it had from the wrong molecule.
    // AND IT LANDS ON A GAMMA OXYGEN, not on the bridge: measured in 1QRA, H1 is
    // 2.54 A from O1G and 4.57 A from O3B, and the substrate is its own base.
    ASSERT_EQ(r->bonds.size(), 1u);
    EXPECT_EQ(r->bonds[0].first, "WH1");
    EXPECT_EQ(r->bonds[0].second, "O1G") << "a gamma oxygen takes it; the bridge is 4.6 A away";
    EXPECT_NEAR(r->bonds[0].length, 0.98f, 1e-4f);

    // THE FREE ENERGY, the only number here from experiment and not from a
    // structure. It is what the new bonds are born holding.
    EXPECT_NEAR(r->energy, 30.5, 1e-9);
    EXPECT_EQ(r->mesh.size(), 2u) << "a larger mesh keeps its born lengths and the LENGTH above is ignored";

    // AND A REACTION CONSERVES CHARGE. Four substitutions read from the repo's
    // own AMBER RNA table drift by +0.3249 e on their own; the residual is
    // carried by the three non-bridging gamma oxygens so the total is exact.
    ASSERT_EQ(r->charges.size(), 7u);
    EXPECT_NEAR(r->charges[0].value, -0.5246f, 1e-4f) << "the attacking oxygen is now an ester oxygen";
    EXPECT_NEAR(r->charges[4].value, -0.5246f, 1e-4f) << "O1G now carries the proton";
    EXPECT_NEAR(r->charges[3].value, -1.1817f, 1e-4f) << "and the bare bridging oxygen what is left over";

    // ONE SITE: a phosphorus is attacked apically, and the water's orientation
    // is a thermal variable measured sweeping 25 to 165 degrees in a few hundred
    // steps once nothing holds it.
    ASSERT_EQ(r->freeRotors.size(), 1u);
    EXPECT_EQ(r->freeRotors[0], "W");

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

// --- CHARGE: the product is a different species, and its charges say so.

TEST(ReactionRuleReader, ReadsTheChargesTheProductCarries)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nMESH E N\n"
                      "CHARGE E -0.5894\nCHARGE N -0.4157\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    const io::ReactionRule * r = reader.rule("r");
    ASSERT_NE(r, nullptr);
    ASSERT_EQ(r->charges.size(), 2u);
    EXPECT_EQ(r->charges[0].label, "E");
    EXPECT_NEAR(r->charges[0].value, -0.5894f, 1e-6f);
    EXPECT_EQ(r->charges[1].label, "N");
    EXPECT_NEAR(r->charges[1].value, -0.4157f, 1e-6f);
}

TEST(ReactionRuleReader, RefusesAChargeOnALabelNoAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nMESH E N\nCHARGE Z -1.0\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which no ATOM declares");
}

TEST(ReactionRuleReader, RefusesAChargeThatIsNotANumber)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nMESH E N\nCHARGE E minus-one\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "CHARGE");
}

// --- FREEROTOR: an orientation deliberately left out of the criterion.

TEST(ReactionRuleReader, ReadsAFreeRotorEnd)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM EO O E\nATOM N N\nSITE E EO\nFREEROTOR N\n"
                      "PAIR E N\nWEIGHT 0.8\nPOST\nMESH E N\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    const io::ReactionRule * r = reader.rule("r");
    ASSERT_NE(r, nullptr);
    ASSERT_EQ(r->freeRotors.size(), 1u);
    EXPECT_EQ(r->freeRotors[0], "N");
}

TEST(ReactionRuleReader, RefusesAFreeRotorOnALabelNoAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nFREEROTOR Z\nPOST\nMESH E N\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which no ATOM declares");
}

// Declaring an end free AND giving it a direction is a contradiction: the whole
// point of the record is that an omission can be told from a decision.
TEST(ReactionRuleReader, RefusesAnEndThatIsBothFreeAndAimed)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM EO O E\nATOM N N\nATOM NCA CA N\n"
                      "SITE E EO\nSITE N NCA\nFREEROTOR N\nPAIR E N\nWEIGHT 0.8\nPOST\nMESH E N\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "also given a SITE");
}

// --- BOND: the one bond a MESH cannot express.

TEST(ReactionRuleReader, ReadsASingleBondTheProductGains)
{
    ReactionFile file("REACTION r\nPRE\nATOM PG PG\nATOM O3B O3B\nATOM W O\nATOM WH2 H2 W\nPAIR PG W\n"
                      "POST\nMESH PG W\nBREAK W WH2\nBOND WH2 O3B 0.98\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    const io::ReactionRule * r = reader.rule("r");
    ASSERT_NE(r, nullptr);
    ASSERT_EQ(r->bonds.size(), 1u);
    EXPECT_EQ(r->bonds[0].first, "WH2");
    EXPECT_EQ(r->bonds[0].second, "O3B");
    EXPECT_NEAR(r->bonds[0].length, 0.98f, 1e-6f);
}

TEST(ReactionRuleReader, RefusesABondOnALabelNoAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nMESH E N\nBOND E Z 1.0\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which no ATOM declares");
}

TEST(ReactionRuleReader, RefusesABondOfAnAtomToItself)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nMESH E N\nBOND E E 1.0\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "bonds an atom to itself");
}

TEST(ReactionRuleReader, RefusesABondWithNoLength)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM N N\nPAIR E N\nPOST\nMESH E N\nBOND E N 0.0\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which is not a length");
}

// A BREAK's third token is a dissociation energy, in kJ.mol-1: that bond becomes
// a Morse well and breaks by being pulled, instead of being dragged out to
// steric contact and deleted. Two tokens keep the old mechanism, which is what
// every template written before this field says.
TEST(ReactionRuleReader, AcceptsADissociationEnergyOnBreak)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 392.7\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    const std::vector<io::ReactionRule> & rules = reader.rules();
    ASSERT_EQ(rules.size(), 1u);
    ASSERT_EQ(rules[0].breaks.size(), 1u);
    // Float precision, because that is all the reader promises: asFloat parses
    // it and Spring::setDissociation takes a float, exactly as ENERGY does.
    EXPECT_FLOAT_EQ(static_cast<float>(rules[0].breaks[0].dissociation), 392.7f);
}

TEST(ReactionRuleReader, ABreakWithoutOneKeepsTheOldMechanism)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    ASSERT_EQ(reader.rules().size(), 1u);
    ASSERT_EQ(reader.rules()[0].breaks.size(), 1u);
    // Zero is the flag for "drag it out and delete it", not a zero-depth well.
    EXPECT_DOUBLE_EQ(reader.rules()[0].breaks[0].dissociation, 0.0);
}

TEST(ReactionRuleReader, RefusesANonPositiveDissociationEnergy)
{
    // A well depth of zero would be indistinguishable from "no Morse", and a
    // negative one is not a well at all. Leaving the token out is how you ask
    // for the old mechanism, and the message says so.
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA -392.7\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "must be positive");
}

TEST(ReactionRuleReader, RefusesAFourthTokenOnBreak)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 392.7 2.1\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "BREAK expects 2 or 3 tokens");
}

// COUPLE scales the depth of every well the rule breaks by the bond order of
// the bond it makes, so one comes undone AS the other forms. It needs both
// halves, and says so rather than being a silent no-op.
TEST(ReactionRuleReader, AcceptsCoupleWithAMorseBreakAndABond)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 73.7\nBOND E N 1.33\nCOUPLE\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    ASSERT_EQ(reader.rules().size(), 1u);
    EXPECT_TRUE(reader.rules()[0].couple);
}

TEST(ReactionRuleReader, CoupleIsOffUnlessAsked)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 73.7\nBOND E N 1.33\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    ASSERT_EQ(reader.rules().size(), 1u);
    EXPECT_FALSE(reader.rules()[0].couple);
}

TEST(ReactionRuleReader, RefusesCoupleWithNoDepthToScale)
{
    // A BREAK with no dissociation energy is deleted, not scaled: there is no
    // well for the bond order to act on.
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA\nBOND E N 1.33\nCOUPLE\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "no depth to scale");
}

TEST(ReactionRuleReader, RefusesCoupleWithNothingBeingMade)
{
    // Built without COMPLETE, which always supplies a MESH: the guard is for a
    // rule that makes nothing at all, and the fixture cannot express that.
    ReactionFile file("REACTION bare\n"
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
                      "POST\n"
                      "BREAK    ECA   NCA   73.7\n"
                      "COUPLE\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "bond being MADE");
}

// PLACE moves the electrophile's group to the product geometry at the firing
// step, the broken bond opened by the declared departure.
TEST(ReactionRuleReader, AcceptsAPlacementDeparture)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 73.7\nPLACE 0.60\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    ASSERT_EQ(reader.rules().size(), 1u);
    EXPECT_NEAR(reader.rules()[0].place, 0.60, 1e-5);
}

TEST(ReactionRuleReader, PlacementIsOffUnlessAsked)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 73.7\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    ASSERT_EQ(reader.rules().size(), 1u);
    // Negative is the flag for "do not place", so that a declared ZERO departure
    // -- place the group but open nothing -- stays a thing one can ask for.
    EXPECT_LT(reader.rules()[0].place, 0.0);
}

TEST(ReactionRuleReader, AcceptsAZeroDeparture)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 73.7\nPLACE 0.0\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    EXPECT_NEAR(reader.rules()[0].place, 0.0, 1e-9);
}

TEST(ReactionRuleReader, RefusesANegativeDeparture)
{
    ReactionFile file(std::string(COMPLETE) + "BREAK ECA NCA 73.7\nPLACE -0.60\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "cannot be negative");
}

// THE AMINE'S THREE BONDS. One antecedent aims a site away from a single
// neighbour, which is right for an apical approach at a phosphorus and wrong
// for a nitrogen: on a tetrahedral centre the lone pair lies 70.53 deg off that
// axis, so max(cos, 0)^2 caps a perfect attack at 1/9 -- below the 0.500 this
// very file's COMPLETE template asks of the product of two ends. Naming all
// three bonds places the fourth direction exactly, since the four unit vectors
// of a tetrahedron sum to zero.
TEST(ReactionRuleReader, ReadsAThirdAntecedentOnASite)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM EO O E\nATOM N N\nATOM NCA CA N\n"
                      "ATOM NH H N\nATOM NH2 H2 N\nSITE E EO\nSITE N NCA NH NH2\n"
                      "PAIR E N\nWEIGHT 0.8\nPOST\nMESH E N\n");
    io::ReactionRuleReader reader(file.path());
    reader.read();
    ASSERT_EQ(reader.rules()[0].sites.size(), 2u);
    const io::ReactionSite & amine = reader.rules()[0].sites[1];
    EXPECT_EQ(amine.antecedent, "NCA");
    EXPECT_EQ(amine.antecedent2, "NH") << "a bare name is an antecedent, not a plane";
    EXPECT_EQ(amine.antecedent3, "NH2");
    EXPECT_EQ(amine.lobeMode, 0) << "three bonds are a lone pair, which has no lobe pair";
}

// A LOBE PAIR AND A LONE PAIR ARE NOT THE SAME CONSTRUCTION, and a file naming
// both would silently get one of them. A lobe pair is an axis plus a plane its
// two lobes sit off -- what a carbonyl carbon's two pi* faces are; a lone pair
// is the bond that is NOT there, which only the bonds that are can place.
TEST(ReactionRuleReader, RefusesALobePlaneAndAThirdAntecedentOnTheSameSite)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM EO O E\nATOM N N\nATOM NCA CA N\n"
                      "ATOM NH H N\nATOM NH2 H2 N\nSITE E EO\nSITE N NCA ^NH:70 NH2\n"
                      "PAIR E N\nWEIGHT 0.8\nPOST\nMESH E N\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "different constructions");
}

// The third antecedent is a label like any other, so a name no ATOM declares is
// a spring to nowhere and has to be refused there too -- the same rule the
// antecedent and the plane already answer to.
TEST(ReactionRuleReader, RefusesAThirdAntecedentNoAtomDeclares)
{
    ReactionFile file("REACTION r\nPRE\nATOM E C\nATOM EO O E\nATOM N N\nATOM NCA CA N\n"
                      "ATOM NH H N\nSITE E EO\nSITE N NCA NH NOPE\n"
                      "PAIR E N\nWEIGHT 0.8\nPOST\nMESH E N\n");
    io::ReactionRuleReader reader(file.path());
    EXPECT_DEATH(reader.read(), "which no ATOM declares");
}
