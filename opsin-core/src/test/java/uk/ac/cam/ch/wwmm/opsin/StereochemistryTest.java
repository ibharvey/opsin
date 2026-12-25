package uk.ac.cam.ch.wwmm.opsin;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNotSame;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.mockito.Mockito.mock;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.hamcrest.MatcherAssert;
import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Disabled;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import org.hamcrest.CoreMatchers;

import java.util.Iterator;

import uk.ac.cam.ch.wwmm.opsin.BondStereo.BondStereoValue;
import uk.ac.cam.ch.wwmm.opsin.OpsinResult.OPSIN_RESULT_STATUS;
import uk.ac.cam.ch.wwmm.opsin.OpsinWarning.OpsinWarningType;
import uk.ac.cam.ch.wwmm.opsin.StereoAnalyser.StereoBond;
import uk.ac.cam.ch.wwmm.opsin.StereoAnalyser.StereoCentre;

public class StereochemistryTest {

	private FragmentManager fm;
	
	@BeforeEach
	public void setup() {
		IDManager idManager = new IDManager();
		fm = new FragmentManager(new SMILESFragmentBuilder(idManager), idManager);
	}
	
	private static NameToStructure n2s;

	@BeforeAll
	public static void intialSetup() {
		n2s = NameToStructure.getInstance();
	}
	
	@AfterAll
	public static void cleanUp(){
		n2s = null;
	}
	
	/*
	 * Tests for finding stereo centres
	 */
	@Test
	public void findStereoCentresBromoChloroFluoroMethane() {
		Fragment f = n2s.parseChemicalName("bromochlorofluoromethane").getStructure();
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		assertEquals(1, stereoAnalyser.findStereoCentres().size());
		assertEquals(0, stereoAnalyser.findStereoBonds().size());
		StereoCentre sc = stereoAnalyser.findStereoCentres().get(0);
		assertNotNull(sc.getStereoAtom());
		Atom stereoAtom = sc.getStereoAtom();
		assertEquals(ChemEl.C, stereoAtom.getElement());
		assertEquals(4, stereoAtom.getID());
	}
	
	@Test
	public void findStereoCentresNacetylleucine() throws CipOrderingException {
		Fragment f = n2s.parseChemicalName("N-acetylleucine").getStructure();
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		assertEquals(1, stereoAnalyser.findStereoCentres().size());
		assertEquals(0, stereoAnalyser.findStereoBonds().size());
		StereoCentre sc = stereoAnalyser.findStereoCentres().get(0);
		assertNotNull(sc.getStereoAtom());
		Atom stereoAtom = sc.getStereoAtom();
		assertEquals(ChemEl.C, stereoAtom.getElement());
		List<Atom> neighbours = sc.getCipOrderedAtoms();
		for (int i = 0; i < neighbours.size(); i++) {
			Atom a = neighbours.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(ChemEl.C, a.getElement());
			}
			else if (i==2){
				assertEquals(ChemEl.C, a.getElement());
			}
			else if (i==3){
				assertEquals(ChemEl.N, a.getElement());
			}
		}
	}
	
	@Test
	public void findStereoCentresBut2ene() {
		Fragment f = n2s.parseChemicalName("but-2-ene").getStructure();
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		assertEquals(0, stereoAnalyser.findStereoCentres().size());
		assertEquals(1, stereoAnalyser.findStereoBonds().size());
		StereoBond sb = stereoAnalyser.findStereoBonds().get(0);
		Bond stereoBond = sb.getBond();
		assertNotNull(stereoBond);
		Atom stereoAtom1 = stereoBond.getFromAtom();
		Atom stereoAtom2 = stereoBond.getToAtom();
		assertNotNull(stereoAtom1);
		assertNotNull(stereoAtom2);
		assertNotSame(stereoAtom1, stereoAtom2);
		if (stereoAtom1.getID() == 2){
			assertEquals(3, stereoAtom2.getID());
		}
		else{
			assertEquals(2, stereoAtom2.getID());
			assertEquals(3, stereoAtom1.getID());
		}
	}
	
	/*
	 * Tests for applying stereochemistry
	 */
	
	@Test
	public void applyStereochemistryLocantedZ() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("(2Z)-but-2-ene").getStructure();
		Atom atom2 = f.getAtomByLocant("2");
		Atom atom3 = f.getAtomByLocant("3");
		assertNotNull(atom2);
		assertNotNull(atom3);
		Bond chiralBond = atom2.getBondToAtom(atom3);
		assertNotNull(chiralBond);
		BondStereo bondStereo = chiralBond.getBondStereo();
		assertNotNull(bondStereo);
		assertEquals("1 2 3 4", atomRefsToIdStr(bondStereo.getAtomRefs4()));
		assertEquals(BondStereoValue.CIS, bondStereo.getBondStereoValue());
	}
	
	@Test
	public void applyStereochemistryLocantedE() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("(2E)-but-2-ene").getStructure();
		Atom atom2 = f.getAtomByLocant("2");
		Atom atom3 = f.getAtomByLocant("3");
		assertNotNull(atom2);
		assertNotNull(atom3);
		Bond chiralBond = atom2.getBondToAtom(atom3);
		assertNotNull(chiralBond);
		BondStereo bondStereo = chiralBond.getBondStereo();
		assertNotNull(bondStereo);
		assertEquals("1 2 3 4", atomRefsToIdStr(bondStereo.getAtomRefs4()));
		assertEquals(BondStereoValue.TRANS, bondStereo.getBondStereoValue());
	}

	@Test
	public void applyStereochemistryUnlocantedZ() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("(Z)-but-2-ene").getStructure();
		Atom atom2 = f.getAtomByLocant("2");
		Atom atom3 = f.getAtomByLocant("3");
		assertNotNull(atom2);
		assertNotNull(atom3);
		Bond chiralBond = atom2.getBondToAtom(atom3);
		assertNotNull(chiralBond);
		BondStereo bondStereo = chiralBond.getBondStereo();
		assertNotNull(bondStereo);
		assertEquals("1 2 3 4", atomRefsToIdStr(bondStereo.getAtomRefs4()));
		assertEquals(BondStereoValue.CIS, bondStereo.getBondStereoValue());
	}
	
	@Test
	public void applyStereochemistryUnlocantedE() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("(E)-but-2-ene").getStructure();
		Atom atom2 = f.getAtomByLocant("2");
		Atom atom3 = f.getAtomByLocant("3");
		assertNotNull(atom2);
		assertNotNull(atom3);
		Bond chiralBond = atom2.getBondToAtom(atom3);
		assertNotNull(chiralBond);
		BondStereo bondStereo = chiralBond.getBondStereo();
		assertNotNull(bondStereo);
		assertEquals("1 2 3 4", atomRefsToIdStr(bondStereo.getAtomRefs4()));
		assertEquals(BondStereoValue.TRANS, bondStereo.getBondStereoValue());
	}
	
	@Test
	public void applyStereochemistryCis() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("cis-but-2-ene").getStructure();
		Atom atom2 = f.getAtomByLocant("2");
		Atom atom3 = f.getAtomByLocant("3");
		assertNotNull(atom2);
		assertNotNull(atom3);
		Bond chiralBond = atom2.getBondToAtom(atom3);
		assertNotNull(chiralBond);
		BondStereo bondStereo = chiralBond.getBondStereo();
		assertNotNull(bondStereo);
		assertEquals("1 2 3 4", atomRefsToIdStr(bondStereo.getAtomRefs4()));
		assertEquals(BondStereoValue.CIS, bondStereo.getBondStereoValue());
	}
	
	@Test
	public void applyStereochemistryTrans() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("trans-but-2-ene").getStructure();
		Atom atom2 = f.getAtomByLocant("2");
		Atom atom3 = f.getAtomByLocant("3");
		assertNotNull(atom2);
		assertNotNull(atom3);
		Bond chiralBond = atom2.getBondToAtom(atom3);
		assertNotNull(chiralBond);
		BondStereo bondStereo = chiralBond.getBondStereo();
		assertNotNull(bondStereo);
		assertEquals("1 2 3 4", atomRefsToIdStr(bondStereo.getAtomRefs4()));
		assertEquals(BondStereoValue.TRANS, bondStereo.getBondStereoValue());
	}
	
	
	@ParameterizedTest
	@CsvSource({
		"cis, R, CIS",
		"trans, R, TRANS",
		"cis, S, CIS",
		"trans, S, TRANS"
	})
	public void applyCisTransToAlkeneWithFullyDefinedRingSubstituent(String cisOrTrans, String ringPosition2Configuration, BondStereoValue expectedStereo) {
		String name = cisOrTrans + "-1-[(1R,2" + ringPosition2Configuration + ")-2-methylcyclohexyl]prop-1-ene";
		OpsinResult result = n2s.parseChemicalName(name);
		assertEquals(OPSIN_RESULT_STATUS.SUCCESS, result.getStatus(), result.getMessage());
		Fragment fragment = result.getStructure();
		List<StereoBond> stereoBonds = new StereoAnalyser(fragment).findStereoBonds();
		assertEquals(1, stereoBonds.size());
		BondStereo bondStereo = stereoBonds.get(0).getBond().getBondStereo();
		assertNotNull(bondStereo, "The cis/trans prefix must define the alkene even when it agrees with the ring configuration");
		assertEquals(expectedStereo, bondStereo.getBondStereoValue());
	}

	@ParameterizedTest
	@ValueSource(strings = {
		"trans-4-hydroxy-4-methylcyclohexanecarboxylic acid trans-(4-methylcyclohexyl)amide",
		"cis-cis-1,2-dimethylcyclohexane",
		"cis-cis-(1R,2S)-1,2-dimethylcyclohexane"
	})
	public void rejectMultipleCisTransDescriptorsForSameRingPair(String name) {
		assertEquals(OPSIN_RESULT_STATUS.FAILURE, n2s.parseChemicalName(name).getStatus());
	}

	@Test
	public void applyStereochemistryLocantedRS() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("(1S,2R)-2-(methylamino)-1-phenylpropan-1-ol").getStructure();
		List<Atom> atomList = f.getAtomList();
		List<Atom> stereoAtoms = new ArrayList<Atom>();
		for (Atom atom : atomList) {
			if (atom.getAtomParity() != null){
				stereoAtoms.add(atom);
			}
		}
		assertEquals(2, stereoAtoms.size());
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		List<StereoCentre> stereoCentres = stereoAnalyser.findStereoCentres();
		assertEquals(2, stereoCentres.size());
		if (stereoCentres.get(0).getStereoAtom().equals(stereoAtoms.get(0))){
			assertEquals(stereoCentres.get(1).getStereoAtom(), stereoAtoms.get(1));
		}
		else{
			assertEquals(stereoCentres.get(0).getStereoAtom(), stereoAtoms.get(1));
			assertEquals(stereoCentres.get(1).getStereoAtom(), stereoAtoms.get(0));
		}
	}

	/**
	 * Check the number of stereo atoms in a molecule name are assigned to the
	 * correct groups.
	 * @param name chemical name
	 * @param nRacExp number of stereo centers expected to be racemic
	 * @param nRelExp number of stereo centers expected to be relative
	 * @param nAbsExp number of stereo centers expected to be absolute
	 */
	void assertEnhancedStereo(String name, int nRacExp, int nRelExp, int nAbsExp) {
		Fragment f = n2s.parseChemicalName(name).getStructure();
		int nRacAtoms = 0;
		int nRelAtoms = 0;
		int nAbsAtoms = 0;
		for (Atom atom : f) {
			if (atom.getAtomParity() != null) {
				if (atom.getStereoGroup().getType() == StereoGroupType.Rac) {
					nRacAtoms++;
				}
				if (atom.getStereoGroup().getType() == StereoGroupType.Rel) {
					nRelAtoms++;
				}
				else if (atom.getStereoGroup().getType() == StereoGroupType.Abs) {
					nAbsAtoms++;
				}
			}
		}
		assertEquals(nRacExp, nRacAtoms, "Incorrect number of racemic stereo centers");
		assertEquals(nRelExp, nRelAtoms, "Incorrect number of relative stereo centers");
		assertEquals(nAbsExp, nAbsAtoms, "Incorrect number of absolute stereo centers");
	}

	@Test
	public void applyStereochemistryLocantedRSracemic() throws StructureBuildingException {
		assertEnhancedStereo("(1RS,2SR)-2-(methylamino)-1-phenylpropan-1-ol", 2, 0, 0);
	}

	@Test
	public void applyStereochemistryLocantedRSrel() throws StructureBuildingException {
		assertEnhancedStereo("(1R*,2S*)-2-(methylamino)-1-phenylpropan-1-ol", 0, 2, 0);
	}

	@Test
	public void applyStereochemistryLocantedPartialRac() throws StructureBuildingException {
		assertEnhancedStereo("(1RS,2R)-2-(methylamino)-1-phenylpropan-1-ol", 1, 0, 1);
	}

	@Test
	public void applyStereochemistryLocantedPartialRel() throws StructureBuildingException {
		assertEnhancedStereo("(1R*,2R)-2-(methylamino)-1-phenylpropan-1-ol", 0, 1, 1);
	}

	@Test
	public void applyStereochemistryRacSlash() throws StructureBuildingException {
		assertEnhancedStereo("(1R/S,2R)-2-(methylamino)-1-phenylpropan-1-ol", 1, 0, 1);
	}

	@Test
	public void applyStereochemistryRelHatStar() throws StructureBuildingException {
		assertEnhancedStereo("(1R^*,2S^*)-2-(methylamino)-1-phenylpropan-1-ol", 0, 2, 0);
	}

	@Test
	public void applyStereochemistryRacemicUnlocanted() throws StructureBuildingException {
		assertEnhancedStereo("rac-1-phenylethan-1-ol", 1, 0, 0);
	}

	@Disabled("not allowed")
	public void applyStereochemistryRacemicMultipleUnlocanted() throws StructureBuildingException {
		assertEnhancedStereo("rac-2-(methylamino)-1-phenylpropan-1-ol", 2, 0, 0);
	}

	@Test
	public void applyStereochemistryRelUnlocanted() throws StructureBuildingException {
		assertEnhancedStereo("rel-1-phenylethan-1-ol", 0, 1, 0);
	}

	@Test
	public void applyStereochemistryRelUnlocanted2() throws StructureBuildingException {
		assertEnhancedStereo("(rac)-1-phenylethan-1-ol", 1, 0, 0);
	}

	@Test
	public void prefixTakesPrecedence() throws StructureBuildingException {
		assertEnhancedStereo("rac-(R*)-1-phenylethan-1-ol", 1, 0, 0);
		assertEnhancedStereo("rel-(RS)-1-phenylethan-1-ol", 0, 1, 0);
	}

	@Test
	public void applyStereochemistryLocantedRorS() throws StructureBuildingException {
		// just for James Davidson, should be rel-(1R)- or 1R*
		assertEnhancedStereo("(1R or S)-1-(1-pentyl-1H-pyrazol-5-yl)ethanol", 0, 1, 0);
	}

	@Test
	public void applyStereochemistryRacCis() throws StructureBuildingException {
		// racemic cis
		assertEnhancedStereo("rac-cis-N4-(2,2-dimethyl-3,4-dihydro-3-oxo-2H-pyrido[3,2-b][1,4]oxazin-6-yl)-N2-[6-[2,6-dimethylmorpholino)pyridin-3-yl]-5-fluoro-2,4-pyrimidinediamine", 2, 0, 0);
	}

	@Test
	public void applyStereochemistryPlusMinus() throws StructureBuildingException {
		assertEnhancedStereo("(+/-)-1-(1-pentyl-1H-pyrazol-5-yl)ethanol", 1, 0, 0);
		assertEnhancedStereo("(±)-1-(1-pentyl-1H-pyrazol-5-yl)ethanol", 1, 0, 0);
	}

	@Test
	public void testBracketNormalisation() throws StereochemistryException {
		MatcherAssert.assertThat(ComponentGenerator.normaliseBinaryBrackets("(R)-and(S)-"),
				CoreMatchers.is("(RS)"));
		MatcherAssert.assertThat(ComponentGenerator.normaliseBinaryBrackets("(R,S)-and(S,R)-"),
				CoreMatchers.is("(RS,SR)"));
		MatcherAssert.assertThat(ComponentGenerator.normaliseBinaryBrackets("(2R,3S)-and(2S,3S)-"),
				CoreMatchers.is("(2RS,3S)"));
		MatcherAssert.assertThat(ComponentGenerator.normaliseBinaryBrackets("(2R,3S)-or(2S,3S)-"),
				CoreMatchers.is("(2R*,3S)"));
	}

	@Test
	public void applyStereochemistryMultipleBrackets() throws StructureBuildingException {
		assertEnhancedStereo("(R)- and (S)-1-(1-pentyl-1H-pyrazol-5-yl)ethanol", 1, 0, 0);
		assertEnhancedStereo("(R)- or (S)-1-(1-pentyl-1H-pyrazol-5-yl)ethanol", 0, 1, 0);
		assertEnhancedStereo("(R,S)- or (S,S)-2-(methylamino)-1-phenylpropan-1-ol", 0, 1, 1);
	}

	@Test
	public void globalRacOrRelAppliesToStatedDescriptors() throws StructureBuildingException {
		//the undefined stereocentres are left as such
		assertEnhancedStereo("rac-1-[(1R,2R)-1,2-dibromo-4-chlorocyclopentyl]piperidine", 2, 0, 0);
		assertEnhancedStereo("rel-1-[(1R,2R)-1,2-dibromo-4-chlorocyclopentyl]piperidine", 0, 2, 0);
		assertEnhancedStereo("rac-1-[(1R,2R)-1,2-dibromo-4,4,5-trichloro-3-fluorocyclopentyl]piperidine", 2, 0, 0);
		assertEquals(n2s.parseChemicalName("1-[(1R,2R)-1,2-dibromo-4-chlorocyclopentyl]piperidine").getSmiles(),
				n2s.parseChemicalName("rac-1-[(1R,2R)-1,2-dibromo-4-chlorocyclopentyl]piperidine").getSmiles());
	}

	@Test
	public void testBridgeheadNitrogenStereo() {
		//InChI does not support most of these stereocentres
		assertEquals("CC1=CC2=C([N@@]3CC4=C([N@](C2)C3)C=CC(=C4)C)C=C1",
				n2s.parseChemicalName("(5S,11S)-2,8-dimethyl-5,6,11,12-tetrahydro-5,11-methanodibenzo[b,f][1,5]diazocine").getSmiles());
		assertEquals("C(=C)[C@@H]1[C@@H]2C[C@H]([N@](C1)CC2)C",
				n2s.parseChemicalName("(1S,2R,4S,5R)-5-ethenyl-2-methyl-1-azabicyclo[2.2.2]octane").getSmiles());
		String[] names = {
				"(1S)-1-methylpiperidine",
				"(1S)-1-ethyl-1-methylhydrazine",
				"(1R,4R)-1,4-diazabicyclo[2.2.2]octane"};//ligands are identical
		for (String name : names) {
			assertEquals(OPSIN_RESULT_STATUS.FAILURE, n2s.parseChemicalName(name).getStatus(), name);
		}
	}

	@Test
	public void onlyApplyRacToPostfix() throws StructureBuildingException {
		assertEnhancedStereo("alanyl-rac-alanine", 1, 0, 1);
	}

	@Test
	public void remoteRacSpecification() throws StructureBuildingException {
		assertEnhancedStereo("rac-tert-butyl 7-[8-(tert-butoxycarbonylamino)-7-fluoro-3-[[(1S,2S,3R)-3-hydroxy-2,3-dimethyl-cyclobutoxy]carbonylamino]-6-isoquinolyl]-8-methyl-2,3-dihydropyrido[2,3-b][1,4]oxazine-1-carboxylate", 3, 0, 0);
		assertEnhancedStereo("(+-)-tert-butyl 7-[8-(tert-butoxycarbonylamino)-7-fluoro-3-[[(1S,2S,3R)-3-hydroxy-2,3-dimethyl-cyclobutoxy]carbonylamino]-6-isoquinolyl]-8-methyl-2,3-dihydropyrido[2,3-b][1,4]oxazine-1-carboxylate", 3, 0, 0);
	}

	// US20080015199A1_2830
	@Test
	public void applyStereochemistryRelUnlocantedRAndS() throws StructureBuildingException {
		assertEnhancedStereo("(R) and (S)-4-{3-[(4-Carbamimidoylphenylamino)-(3,5-dimethoxyphenyl)methyl]-5-oxo-4,5-dihydro-[1,2,4]triazol-1-yl}thiazole-5-carboxylic acid", 1, 0, 0);
	}

	@Test
	public void racemicPeptides() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("DL-alanyl-DL-alanine").getStructure();
		Map<StereoGroup, Integer> counter = new HashMap<>();
		for (Atom atom : f) {
			if (atom.getAtomParity() != null) {
				StereoGroup key = atom.getStereoGroup();
				Integer count = counter.get(key);
				counter.put(key, count != null ? count + 1 : 1);
			}
		}
		assertEquals(2, counter.size());
		Iterator<Integer> iterator = counter.values().iterator();
		assertEquals(1, (int)iterator.next());
		assertEquals(1, (int)iterator.next());
	}

	@Test
	public void racemicCarbohydrates() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("4-O-α-DL-Glucopyranosyl-α-DL-glucose").getStructure();
		Map<StereoGroup, Integer> counter = new HashMap<>();
		for (Atom atom : f) {
			if (atom.getAtomParity() != null &&
				atom.getStereoGroup().getType() == StereoGroupType.Rac) {
				StereoGroup key = atom.getStereoGroup();
				Integer count = counter.get(key);
				counter.put(key, count != null ? count + 1 : 1);
			}
		}
		assertEquals(2, counter.size());
		Iterator<Integer> iterator = counter.values().iterator();
		assertEquals(4, (int)iterator.next());
		assertEquals(4, (int)iterator.next());
	}

	@Test
	public void avoidCollisionOfRacemicDefinitions() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("DL-alanyl-(RS)-butan-2-ol").getStructure();
		Map<StereoGroup, Integer> counter = new HashMap<>();
		for (Atom atom : f) {
			if (atom.getAtomParity() != null) {
				StereoGroup key = atom.getStereoGroup();
				Integer count = counter.get(key);
				counter.put(key, count != null ? count + 1 : 1);
			}
		}
		assertEquals(2, counter.size());
		Iterator<Integer> iterator = counter.values().iterator();
		assertEquals(1, (int)iterator.next());
		assertEquals(1, (int)iterator.next());
	}

	@Test
	public void applyStereochemistryLocantedRandS() throws StructureBuildingException {
		Fragment f         = n2s.parseChemicalName("(1R and S)-1-(1-pentyl-1H-pyrazol-5-yl)ethanol").getStructure();
		int      nRacAtoms = 0;
		for (Atom atom : f) {
			if (atom.getAtomParity() != null && atom.getStereoGroup().getType() == StereoGroupType.Rac) {
				nRacAtoms++;
			}
		}
		assertEquals(1, nRacAtoms);
	}
	
	@Test
	public void testCIPpriority1() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C(Br)(F)([H])Cl");
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(ChemEl.F, a.getElement());
			}
			else if (i==2){
				assertEquals(ChemEl.Cl, a.getElement());
			}
			else if (i==3){
				assertEquals(ChemEl.Br, a.getElement());
			}
		}
	}
	
	@Test
	public void testCIPpriority2() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C([H])(C1CC1)(C1CCC1)O");
		List<Atom> cipOrdered =  new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(3, a.getID());
			}
			else if (i==2){
				assertEquals(6, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.O, a.getElement());
			}
		}
	}
	
	
	@Test
	public void testCIPpriority3() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("[C](N)(C1=CC(O)=CC=C1)([H])C2=CC=C(O)C=C2");
		List<Atom> cipOrdered =  new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(11, a.getID());
			}
			else if (i==2){
				assertEquals(3, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.N, a.getElement());
			}
		}
	}
	
	@Test
	public void testCIPpriority4() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("[C](N)(C1CC(O)CCC1)([H])C2CCC(O)CC2");
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(11, a.getID());
			}
			else if (i==2){
				assertEquals(3, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.N, a.getElement());
			}
		}
	}

	@Test
	public void testCIPpriority5() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C1([H])(C(=O)O[H])C([H])([H])SC([H])([H])N([H])1");
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(3, a.getID());
			}
			else if (i==2){
				assertEquals(7, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.N, a.getElement());
			}
		}
	}
	
	@Test
	public void testCIPpriority6() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C1([H])(O)C([H])(C([H])([H])[H])OC([H])([H])C([H])([H])C1([H])(O[H])");
		List<Atom> cipOrdered =  new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(17, a.getID());
			}
			else if (i==2){
				assertEquals(4, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.O, a.getElement());
			}
		}
	}
	
	@Test
	public void testCIPpriority7() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("[H]OC2([H])(C([H])([H])C([H])([H])C3([H])(C4([H])(C([H])([H])C([H])([H])C1=C([H])C([H])([H])C([H])([H])C([H])([H])C1([H])C4([H])(C([H])([H])C([H])([H])C23(C([H])([H])[H])))))");
		List<Atom> cipOrdered =  new CipSequenceRules(f.getAtomList().get(34)).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(37, a.getID());
			}
			else if (i==2){
				assertEquals(13, a.getID());
			}
			else if (i==3){
				assertEquals(33, a.getID());
			}
		}
	}
	
	@Test
	public void testCIPpriority8() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("(6aR)-6-phenyl-6,6a-dihydroisoindolo[2,1-a]quinazoline-5,11-dione").getStructure();
		List<Atom> cipOrdered = new CipSequenceRules(f.getAtomByLocant("6a")).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(ChemEl.C, a.getElement());
			}
			else if (i==2){
				assertEquals("6", a.getFirstLocant());
			}
			else if (i==3){
				assertEquals("12", a.getFirstLocant());
			}
		}
	}
	
	@Test
	public void testCIPpriority9() throws StructureBuildingException {
	  Fragment f = fm.buildSMILES("C1(C=C)CC1C2=CC=CC=C2");
		fm.makeHydrogensExplicit();
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(4, a.getID());
			}
			else if (i==2){
				assertEquals(2, a.getID());
			}
			else if (i==3){
				assertEquals(5, a.getID());
			}
		}
	}
	
	@Test
	public void testCIPpriority10() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C(O[H])([H])(C1([H])C([H])(F)C([H])(Cl)C([H])([H])C([H])(I)C1([H])([H]))C1([H])C([H])(F)C([H])(Br)C([H])([H])C([H])(Cl)C1([H])([H])");
		fm.makeHydrogensExplicit();
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(5, a.getID());
			}
			else if (i==2){
				assertEquals(22, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.O, a.getElement());
			}
		}
	}
	
	@Test
	public void testCIPpriority11() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C17C=CC23C45OC6C19.O74.O2C3.C5.C6(C)C.C9");
		fm.makeHydrogensExplicit();
		//stereocentres at 1,4,5,7,8
		List<Atom> atomList = f.getAtomList();
		List<Atom> cipOrdered = new CipSequenceRules(atomList.get(0)).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(2, a.getID());
			}
			else if (i==2){
				assertEquals(8, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.O, a.getElement());
			}
		}
		cipOrdered = new CipSequenceRules(atomList.get(3)).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(3, a.getID());
			}
			else if (i==1){
				assertEquals(11, a.getID());
			}
			else if (i==2){
				assertEquals(5, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.O, a.getElement());
			}
		}
		cipOrdered = new CipSequenceRules(atomList.get(4)).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(12, a.getID());
			}
			else if (i==1){
				assertEquals(4, a.getID());
			}
			else if (i==2){
				assertEquals(6, a.getID());
			}
			else if (i==3){
				assertEquals(9, a.getID());
			}
		}
		cipOrdered = new CipSequenceRules(atomList.get(6)).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(13, a.getID());
			}
			else if (i==2){
				assertEquals(8, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.O, a.getElement());
			}
		}
		cipOrdered = new CipSequenceRules(atomList.get(7)).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(16, a.getID());
			}
			else if (i==2){
				assertEquals(7, a.getID());
			}
			else if (i==3){
				assertEquals(1,  a.getID());
			}
		}
	}
	
	@Test
	public void testCIPpriority12() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C1(C)(CCC(=O)N1)CCC(=O)NC(C)C");
		fm.makeHydrogensExplicit();
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(2, a.getID());
			}
			else if (i==1){
				assertEquals(3, a.getID());
			}
			else if (i==2){
				assertEquals(8, a.getID());
			}
			else if (i==3){
				assertEquals(ChemEl.N, a.getElement());
			}
		}
	}
	
	@Test
	public void testCIPpriority13() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C(O)(C#CC)C1=CC=CC=C1");
		fm.makeHydrogensExplicit();
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(ChemEl.H, a.getElement());
			}
			else if (i==1){
				assertEquals(6, a.getID());
			}
			else if (i==2){
				assertEquals(3, a.getID());
			}
			else if (i==3){
				assertEquals(2, a.getID());
			}
		}
	}
	
	@Test
	public void testCIPpriority14() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C(Cl)([2H])([3H])[H]");
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		for (int i = 0; i < cipOrdered.size(); i++) {
			Atom a = cipOrdered.get(i);
			if (i==0){
				assertEquals(5, a.getID());
			}
			else if (i==1){
				assertEquals(3, a.getID());
			}
			else if (i==2){
				assertEquals(4, a.getID());
			}
			else if (i==3){
				assertEquals(2, a.getID());
			}
		}
	}
	
	@Test
	public void testCIPpriority15() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C([H])(O)(C(C(F)CCl)CCBr)C(C(F)CF)CCI");
		fm.makeHydrogensExplicit();
		List<Atom> cipOrdered = new CipSequenceRules(f.getFirstAtom()).getNeighbouringAtomsInCipOrder();
		assertEquals(4, cipOrdered.size());
		assertEquals(2, cipOrdered.get(0).getID());
		assertEquals(12, cipOrdered.get(1).getID());
		assertEquals(4, cipOrdered.get(2).getID());
		assertEquals(3, cipOrdered.get(3).getID());
	}
	
	@Test()
	public void testCipUnassignable() {
		assertThrows(CipOrderingException.class, () -> {
			// two sides of ring are identical
			Fragment f = fm.buildSMILES("NC1(O)CCC(CCC2CCCCC2)CC1");
			new CipSequenceRules(f.getAtomList().get(1)).getNeighbouringAtomsInCipOrder();
		});
	}
	
	@Test
	public void testAtomParityEquivalence1() {
		Atom a1= new Atom(1, ChemEl.C, mock(Fragment.class));
		Atom a2= new Atom(2, ChemEl.C, mock(Fragment.class));
		Atom a3= new Atom(3, ChemEl.C, mock(Fragment.class));
		Atom a4= new Atom(4, ChemEl.C, mock(Fragment.class));
		Atom[] atomRefs1 = new Atom[]{a1,a2,a3,a4};
		Atom[] atomRefs2 = new Atom[]{a3,a4,a1,a2};
		//2 swaps (4 by bubble sort)
		assertEquals(true, StereochemistryHandler.checkEquivalencyOfAtomsRefs4AndParity(atomRefs1, 1, atomRefs2, 1));
		assertEquals(false, StereochemistryHandler.checkEquivalencyOfAtomsRefs4AndParity(atomRefs1, 1, atomRefs2, -1));
	}
	
	@Test
	public void testAtomParityEquivalence2() {
		Atom a1= new Atom(1, ChemEl.C, mock(Fragment.class));
		Atom a2= new Atom(2, ChemEl.C, mock(Fragment.class));
		Atom a3= new Atom(3, ChemEl.C, mock(Fragment.class));
		Atom a4= new Atom(4, ChemEl.C, mock(Fragment.class));
		Atom[] atomRefs1 = new Atom[]{a1,a2,a3,a4};
		Atom[] atomRefs2 = new Atom[]{a2,a4,a1,a3};
		//3 swaps
		assertEquals(false, StereochemistryHandler.checkEquivalencyOfAtomsRefs4AndParity(atomRefs1, 1, atomRefs2, 1));
		assertEquals(true, StereochemistryHandler.checkEquivalencyOfAtomsRefs4AndParity(atomRefs1, 1, atomRefs2, -1));
	}
	
	@Test
	public void testCisTransUnambiguous() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("[H]C([H])([H])C([H])=C([H])C([H])([H])[H]");
		assertEquals(true, StereochemistryHandler.cisTransUnambiguousOnBond(f.findBond(5, 7)));
	}
	
	@Test
	public void testCisTransAmbiguous() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("[H]C([H])([H])C(Cl)=C([H])C([H])([H])[H]");
		assertEquals(false, StereochemistryHandler.cisTransUnambiguousOnBond(f.findBond(5, 7)));
	}
	
	@Test
	public void testChiralAtomWhichBecomesAchiral() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("alpha-amino-alanine").getStructure();
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		assertEquals(0, stereoAnalyser.findStereoCentres().size());
		assertEquals(0, stereoAnalyser.findStereoBonds().size());
		Atom formerChiralCentre = f.getAtomByLocantOrThrow("alpha");
		assertNull(formerChiralCentre.getAtomParity(), "This atom is no longer a chiral centre and hence should not have an associated atom parity");
	}
	
	@Test
	public void testChiralBondWhichBecomesAchiral() throws StructureBuildingException {
		Fragment f = n2s.parseChemicalName("3-methylcrotonic acid").getStructure();
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		assertEquals(0, stereoAnalyser.findStereoCentres().size());
		assertEquals(0, stereoAnalyser.findStereoBonds().size());
		Bond formerChiralBond = f.getAtomByLocantOrThrow("2").getBondToAtomOrThrow(f.getAtomByLocantOrThrow("3"));
		assertNull(formerChiralBond.getBondStereo(), "This Bond is no longer a chiral centre and hence should not have an associated bond stereo");
	}
	
	@Test
	public void testIsTetrahedral() throws StructureBuildingException {
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("C(N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[Si](N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[Ge](N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[N+](N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[P+](N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[As+](N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[B-](N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[Sn](N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[N](=N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[P](=N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[S](=N)(=O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[S+](=N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[S](=O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[S+](O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("N1(C)(OS1)").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[Se](=N)(=O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[Se+](=N)(O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[Se](=O)(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isKnownPotentiallyStereogenic(fm.buildSMILES("[Se+](O)(Cl)Br").getFirstAtom()));
	}
	
	@Test
	public void testAchiralDueToResonance() throws StructureBuildingException {
		assertEquals(true, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("[S](=N)(=O)([O-])Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("[S](=O)([O-])Br").getFirstAtom()));
		assertEquals(false, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("[S](=S)([O-])Br").getFirstAtom()));
		assertEquals(false, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("C(N)([O-])(Cl)Br").getFirstAtom()));
	}
	
	@Test
	public void testAchiralDueToTautomerism() throws StructureBuildingException {
		assertEquals(true, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("[S](=N)(=O)([OH])Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("[S](=O)([OH])Br").getFirstAtom()));
		assertEquals(false, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("[S](=S)([OH])Br").getFirstAtom()));
		assertEquals(false, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("C(N)([OH])(Cl)Br").getFirstAtom()));
		assertEquals(true, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("N([H])(CC)(C)").getFirstAtom()));
		assertEquals(false, StereoAnalyser.isAchiralDueToResonanceOrTautomerism(fm.buildSMILES("N1(C)(OS1)").getFirstAtom()));
	}
	
	@Test
	public void testFindPseudoAsymmetricCarbon1() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("OCC(O)C(O)C(O)CO");
		fm.makeHydrogensExplicit();
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		List<StereoCentre> stereoCentres = stereoAnalyser.findStereoCentres();
		assertEquals(3, stereoCentres.size());
		for (int i = 0; i < stereoCentres.size(); i++) {
			StereoCentre stereocentre = stereoCentres.get(i);
			if (i < 2){
				assertEquals(true, stereocentre.isTrueStereoCentre());
			}
			else{
				assertEquals(false, stereocentre.isTrueStereoCentre());
				assertEquals(5, stereocentre.getStereoAtom().getID());
			}
		}
	}
	
	@Test
	public void testFindPseudoAsymmetricCarbon2() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("OCC(O)C(C(Cl)(Br)C)(C(Cl)(Br)C)C(O)CO");
		fm.makeHydrogensExplicit();
		StereoAnalyser stereoAnalyser = new StereoAnalyser(f);
		List<StereoCentre> stereoCentres = stereoAnalyser.findStereoCentres();
		assertEquals(5, stereoCentres.size());
		for (int i = 0; i < stereoCentres.size(); i++) {
			StereoCentre stereocentre = stereoCentres.get(i);
			if (i <4){
				assertEquals(true, stereocentre.isTrueStereoCentre());
			}
			else{
				assertEquals(false, stereocentre.isTrueStereoCentre());
				assertEquals(5, stereocentre.getStereoAtom().getID());
			}
		}
	}
	
	@Test
	public void testAmbiguousStereoTerm() {
		OpsinResult result = n2s.parseChemicalName("trans-N-[2-Chloro-5-(2-methoxyethyl)benzyl]-N-cyclopropyl-4-hydroxy-4-(1-methyl-2-oxo-1,2-dihydro-4-pyridinyl)-3-piperidinecarboxamide");
		assertEquals(OPSIN_RESULT_STATUS.WARNING, result.getStatus());
		assertEquals(1, result.getWarnings().size());
		assertEquals(OpsinWarningType.APPEARS_AMBIGUOUS, result.getWarnings().get(0).getType());
	}

	@Test
	public void test_M_BiNOL() {
		OpsinResult result = n2s.parseChemicalName("(M)-1,1'-binaphth-2,2'-diol");
		Assertions.assertEquals("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wU:0.0|",
								result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK));
	}

	@Test
	public void test_P_BiNOL() {
		OpsinResult result = n2s.parseChemicalName("(P)-1,1'-binaphth-2,2'-diol");
		Assertions.assertEquals("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wD:0.0|",
								result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK));
	}

	@Test
	public void test_Ra_BiNOL() {
		OpsinResult result = n2s.parseChemicalName("(Ra)-1,1'-binaphth-2,2'-diol");
		Assertions.assertEquals("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wU:0.0|",
								result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK));
	}

	@Test
	public void test_Sa_BiNOL() {
		OpsinResult result = n2s.parseChemicalName("(Sa)-1,1'-binaphth-2,2'-diol");
		Assertions.assertEquals("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wD:0.0|",
								result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK));
	}

	@Test
	public void test_R_BiNOL() {
		OpsinResult result = n2s.parseChemicalName("(R)-1,1'-binaphth-2,2'-diol");
		Assertions.assertEquals("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wU:0.0|",
								result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK));
	}

	@Test
	public void test_S_BiNOL() {
		OpsinResult result = n2s.parseChemicalName("(S)-1,1'-binaphth-2,2'-diol");
		Assertions.assertEquals("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wD:0.0|",
								result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK));
	}

	@Test
	public void test_M_InterfragmentBonds() {
		OpsinResult result = n2s.parseChemicalName("(M)-1-(2-methyl-6-iodophenyl)-2-methyl-5-bromopyrrole");
		Assertions.assertEquals("CC1=C(C(=CC=C1)I)N1C(=CC=C1Br)C |wU:2.1|",
								result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK));
	}

	@Test
	public void testAxialStereoNotFound() {
		OpsinResult result = n2s.parseChemicalName("(M)-1,1'-binaphthalene");
		Assertions.assertEquals(OPSIN_RESULT_STATUS.FAILURE,
								result.getStatus());
		Assertions.assertEquals("Could not find bond that: <stereoChemistry type=\"axial\" value=\"M\" stereoGroup=\"Abs\">M</stereoChemistry> appeared to be referring to",
								result.getMessage());

		NameToStructureConfig config = NameToStructureConfig.getDefaultConfigInstance();
		config.setWarnRatherThanFailOnUninterpretableStereochemistry(true);
		result = n2s.parseChemicalName("(M)-1,1'-binaphthalene", config);
		Assertions.assertEquals(OPSIN_RESULT_STATUS.WARNING,
								result.getStatus());
		Assertions.assertEquals("C1(=CC=CC2=CC=CC=C12)C1=CC=CC2=CC=CC=C12",
								result.getSmiles());
	}

	@Test
	public void testAxialStereoDistinguishesOppositeConfigurations() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("C1=CC=C2C(=C1)C=CC(=C2C3=C(C=CC4=CC=CC=C43)O)O");
		fm.makeHydrogensExplicit();
		Bond b = f.getAtomByID(10).getBondToAtom(f.getAtomByID(11));
		b.setBondStereo(new BondStereo(
				new Atom[]{f.getAtomByID(12), f.getAtomByID(20),
						   f.getAtomByID(4), f.getAtomByID(9)},
				BondStereoValue.RIGHT));
		String expected = SMILESWriter.generateSmiles(f, SmilesOptions.CXSMILES_ATROPISOMERS_HACK);
		b.setBondStereo(new BondStereo(
				new Atom[]{f.getAtomByID(12), f.getAtomByID(20),
						   f.getAtomByID(9), f.getAtomByID(4)},
				BondStereoValue.RIGHT));

		assertNotEquals(expected,
						SMILESWriter.generateSmiles(f, SmilesOptions.CXSMILES_ATROPISOMERS_HACK),
						"Different configuration must not give same extended SMILES");
	}

	@Test
	public void testRacemicAndRelativeAxialStereoRejected() {
		String stem = "1,1'-binaphth-2,2'-diol";
		String[] prefixes = {"(RS)-", "(R*)-", "rac-(R)-", "rel-(R)-",
				"rac-(Ra)-", "rel-(Sa)-", "rac-(M)-", "rel-(P)-",
				"(rac)-(M)-", "(rel)-(P)-"};
		for (String prefix : prefixes) {
			OpsinResult result = n2s.parseChemicalName(prefix + stem);
			assertEquals(OPSIN_RESULT_STATUS.FAILURE, result.getStatus(), prefix);
			assertEquals("Racemic or relative axial stereochemistry is not currently supported",
					result.getMessage(), prefix);

			NameToStructureConfig config = NameToStructureConfig.getDefaultConfigInstance();
			config.setWarnRatherThanFailOnUninterpretableStereochemistry(true);
			result = n2s.parseChemicalName(prefix + stem, config);
			assertEquals(OPSIN_RESULT_STATUS.WARNING, result.getStatus(), prefix);
			assertEquals(OpsinWarningType.STEREOCHEMISTRY_IGNORED,
					result.getWarnings().get(0).getType(), prefix);
			assertEquals(n2s.parseChemicalName(stem).getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK),
					result.getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK), prefix);
		}
	}

	private void assertAxialSmiles(String expectedSmiles, String name) {
		assertEquals(expectedSmiles, n2s.parseChemicalName(name).getSmiles(SmilesOptions.CXSMILES_ATROPISOMERS_HACK), name);
	}

	/**
	 * Expected values checked with RDKit's CIP labeler (which gives M/P for these)
	 */
	@Test
	public void testAxialStereoDuplicatesAtomAtEndOfAxis() {
		//the axis atom has a double bond to C-2, so C-2 has a duplicate carbon for it
		assertAxialSmiles("ClCC1=C(C2=CC=CC=C2C=C1)C1=C(C=CC=C1C)Cl |wU:3.2|", "(M)-2-(chloromethyl)-1-(2-chloro-6-methylphenyl)naphthalene");
		assertAxialSmiles("CC1=C(C2=CC=CC=C2C=C1)C1=C(C=CC2=CC=CC=C12)C |wU:2.1|", "(M)-2,2'-dimethyl-1,1'-binaphthalene");
	}

	@Test
	public void testAxialStereoInMacrocycle() {
		//the axis is a ring closure in the SMILES
		assertAxialSmiles("BrC1=C2C(=CC=C1CCCCCCCCC1=CC2=C(C=C1)F)I |wU:17.17|", "(M)-2^2-bromo-1^4-fluoro-2^6-iodo-1(3,1),2(1,3)-dibenzenacyclodecaphane");
		assertAxialSmiles("BrC1=C2C(=CC=C1CCCCCCCCC1=CC2=C(C=C1)F)I |wD:17.17|", "(P)-2^2-bromo-1^4-fluoro-2^6-iodo-1(3,1),2(1,3)-dibenzenacyclodecaphane");
	}

	@Test
	public void testLocantedAxialStereo() {
		assertAxialSmiles("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wU:0.0|", "(1M)-[1,1'-binaphthalene]-2,2'-diol");
		assertAxialSmiles("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O |wD:0.0|", "(1P)-[1,1'-binaphthalene]-2,2'-diol");
		assertAxialSmiles("COC1=C(C2=CC=CC=C2C=C1)C1=NC=CC2=CC=CC=C12 |wU:3.2|", "(1M)-1-(2-methoxynaphthalen-1-yl)isoquinoline");
		assertAxialSmiles("OC1=C(C2=CC=CC=C2C=C1)C=1C(=CC=C2C=CC=CC12)C(=O)OC |wD:2.1|", "(1P)-methyl 2'-hydroxy-[1,1'-binaphthalene]-2-carboxylate");
	}

	@Test
	public void testUnsupportedAxialStereoRejected() {
		String[] names = {
				"(3P)-[1,1'-binaphthalene]-2,2'-diol",//wrong locant
				"(1^1P)-1,4(1,4)-dibenzenacyclohexaphane-1^2-carboxylic acid",//chirality plane
				"(P)-hexahelicene"};//helicity
		for (String name : names) {
			OpsinResult result = n2s.parseChemicalName(name);
			assertEquals(OPSIN_RESULT_STATUS.FAILURE, result.getStatus(), name);

			NameToStructureConfig config = NameToStructureConfig.getDefaultConfigInstance();
			config.setWarnRatherThanFailOnUninterpretableStereochemistry(true);
			result = n2s.parseChemicalName(name, config);
			assertEquals(OPSIN_RESULT_STATUS.WARNING, result.getStatus(), name);
			assertEquals(OpsinWarningType.STEREOCHEMISTRY_IGNORED, result.getWarnings().get(0).getType(), name);
		}
	}

	@Test
	public void testCumulenes() throws StructureBuildingException {
		Fragment f = fm.buildSMILES("CC=C=CC=C=C=CC=C=C=C=CC=C=CC");
		fm.makeHydrogensExplicit();
		List<Cumulene> cumulenes = Cumulene.findCumulenes(f.getBondSet(), new StereoAnalyser(f), Collections.<Atom>emptySet());
		assertEquals(4, cumulenes.size());
		int[] sizes = {3, 4, 5, 3};
		for (int i = 0; i < sizes.length; i++) {
			assertEquals(sizes[i], cumulenes.get(i).getChain().size());
			assertEquals(sizes[i] % 2 == 1, cumulenes.get(i).isAxiallyChiral());
			assertTrue(cumulenes.get(i).isConstitutionallyStereogenic());
		}
	}

	@Test
	public void testCumulenesNotStereogenic() throws StructureBuildingException {
		for (String smiles : new String[] {"CC=C=C", "CC=C=C(C)C", "C1C=C=CCC1", "CC=CC=CC"}) {
			Fragment f = fm.buildSMILES(smiles);
			fm.makeHydrogensExplicit();
			assertEquals(0, Cumulene.findCumulenes(f.getBondSet(), new StereoAnalyser(f), Collections.<Atom>emptySet()).size(), smiles);
		}
	}

	@Test
	public void testAxialStereoOfCumulenes() {
		String m = "CC=[C@]=CC";
		String p = "CC=[C@@]=CC";
		for (String prefix : new String[] {"(M)-", "(Ra)-", "(R)-", "(2M)-", "(2Ra)-"}) {
			assertEquals(m, n2s.parseChemicalName(prefix + "penta-2,3-diene").getSmiles(), prefix);
		}
		for (String prefix : new String[] {"(P)-", "(Sa)-", "(S)-", "(2P)-", "(2Sa)-"}) {
			assertEquals(p, n2s.parseChemicalName(prefix + "penta-2,3-diene").getSmiles(), prefix);
		}
		//not expressible in InChI
		assertEquals("CC=C=[C@@]=C=CC", n2s.parseChemicalName("(2P)-hepta-2,3,4,5-tetraene").getSmiles());
		//ring closure on a terminal atom of the allene.
		assertEquals("C1=[C@]=CCCCCCC1", n2s.parseChemicalName("(1P)-cyclonona-1,2-diene").getSmiles());
		assertEquals("C1=[C@]=CCCCCCC1", n2s.parseChemicalName("[1(3)P]-cyclonona-1,2-diene").getSmiles());
	}

	@Test
	public void testRacemicAndRelativeCumulenes() {
		OpsinResult result = n2s.parseChemicalName("rac-(M)-penta-2,3-diene");
		assertEquals("CC=C=CC", result.getSmiles());
		assertEquals("CC=[C@]=CC |r|", result.getSmiles(SmilesOptions.CXSMILES_ENHANCED_STEREO));
		result = n2s.parseChemicalName("rel-(2P)-penta-2,3-diene");
		assertEquals("CC=[C@@]=CC |o1:2|", result.getSmiles(SmilesOptions.CXSMILES_ENHANCED_STEREO));
	}

	@Test
	public void testCisTransStereoOfCumulenes() {
		assertEquals("C\\C=C=C=C/C", n2s.parseChemicalName("(2Z)-hexa-2,3,4-triene").getSmiles());
		assertEquals("C\\C=C=C=C\\C", n2s.parseChemicalName("trans-hexa-2,3,4-triene").getSmiles());
		//conjugated so the slashes must be consistent
		assertEquals("CC\\C=C=C=C/C=C/CC", n2s.parseChemicalName("(3Z,7E)-deca-3,4,5,7-tetraene").getSmiles());
		assertEquals("Cl\\C=C=C=C/C=C=C=C/Cl", n2s.parseChemicalName("(1Z,5E)-1,8-dichloroocta-1,2,3,5,6,7-hexaene").getSmiles());
	}

	@Test
	public void testUninterpretableStereoOfCumulenes() {
		String[] names = {
				"(2M)-buta-1,2-diene",//not chiral
				"(1P)-cyclohexa-1,2-diene",
				"(5m)-penta-2,3-diene",
				"(3E)-hexa-2,3,4-triene",//not the start of a cumulene
				"(2E)-penta-2,3-diene",
				"(2M)-hexa-2,3,4-triene"};
		for (String name : names) {
			assertEquals(OPSIN_RESULT_STATUS.FAILURE, n2s.parseChemicalName(name).getStatus(), name);
		}
	}

	@Test
	public void testXiStereo() {
		assertEquals("CC=CCC", n2s.parseChemicalName("(2\u039E)-pent-2-ene").getSmiles());
		assertEquals("CC=C=CC", n2s.parseChemicalName("(2xi)-penta-2,3-diene").getSmiles());
		assertAxialSmiles("C=1(C(=CC=C2C=CC=CC12)O)C=1C(=CC=C2C=CC=CC12)O", "(1xi)-[1,1'-binaphthalene]-2,2'-diol");
		assertEquals(n2s.parseChemicalName("(5E)-hepta-2,5-diene").getSmiles(), n2s.parseChemicalName("(2xi,5E)-hepta-2,5-diene").getSmiles());
		assertEquals(OPSIN_RESULT_STATUS.FAILURE, n2s.parseChemicalName("(4xi)-pent-2-ene").getStatus());
	}

	@Test
	public void testRacemicAndRelativeWithPseudoasymmetricCentre() {
		//the configuration of the pseudoasymmetric centre is also inverted in the enantiomer
		assertEnhancedStereo("(1RS,2SR,4r)-cyclopentane-1,2,4-triol", 3, 0, 0);
		assertEnhancedStereo("rac-(1R,2S,4r)-cyclopentane-1,2,4-triol", 3, 0, 0);
		assertEnhancedStereo("(1R*,2S*,4r*)-cyclopentane-1,2,4-triol", 0, 3, 0);
		assertEnhancedStereo("(1R,2S,4r)-cyclopentane-1,2,4-triol", 0, 0, 3);
	}

	@ParameterizedTest
	@CsvSource(delimiter = '|', value = {
			"(1R,4R)-4-ethylcyclohexan-1-ol|no structure has the specified descriptors",
			"(1r,4s)-4-ethylcyclohexan-1-ol|no structure has the specified descriptors",
			"(2R,3S,4S)-2,4-dichloropentan-3-ol|no structure has the specified descriptors",
			"(1r)-4-ethylcyclohexan-1-ol|descriptors depend on stereochemistry that was not specified",
			"(1Z,4S)-1-ethylidene-4-methylcyclohexane|no structure has the specified descriptors"
	})
	public void testUnsatisfiableDescriptors(String name, String expectedMessage) {
		OpsinResult result = n2s.parseChemicalName(name);
		assertEquals(OPSIN_RESULT_STATUS.FAILURE, result.getStatus());
		assertEquals("Failed to assign CIP stereochemistry, " + expectedMessage, result.getMessage());

		NameToStructureConfig config = NameToStructureConfig.getDefaultConfigInstance();
		config.setWarnRatherThanFailOnUninterpretableStereochemistry(true);
		result = n2s.parseChemicalName(name, config);
		assertEquals(OPSIN_RESULT_STATUS.WARNING, result.getStatus());
		assertEquals(OpsinWarningType.STEREOCHEMISTRY_IGNORED, result.getWarnings().get(0).getType());
	}

	@Test
	public void testCisTransCheckedAgainstPseudoasymmetricDescriptors() {
		assertEquals(OPSIN_RESULT_STATUS.SUCCESS, n2s.parseChemicalName("trans-(1r,4r)-4-ethylcyclohexan-1-ol").getStatus());
		assertEquals(OPSIN_RESULT_STATUS.FAILURE, n2s.parseChemicalName("cis-(1r,4r)-4-ethylcyclohexan-1-ol").getStatus());
	}

	private String atomRefsToIdStr(Atom[] atomRefs4) {
		StringBuilder sb = new StringBuilder();
		for (int i = 0; i < atomRefs4.length; i++) {
			sb.append(atomRefs4[i].getID());
			if (i + 1 < atomRefs4.length) {
				sb.append(' ');
			}
		}
		return sb.toString();
	}
}
