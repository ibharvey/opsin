package uk.ac.cam.ch.wwmm.opsin;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import uk.ac.cam.ch.wwmm.opsin.CipLabeller.Descriptor;

public class CipLabellerTest {

	private FragmentManager fm;

	@BeforeEach
	public void setup() {
		IDManager idManager = new IDManager();
		fm = new FragmentManager(new SMILESFragmentBuilder(idManager), idManager);
	}

	private Fragment buildFragment(String smiles) throws StructureBuildingException {
		Fragment fragment = fm.buildSMILES(smiles);
		fm.makeHydrogensExplicit();
		return fragment;
	}

	@ParameterizedTest
	@CsvSource({
			//constitutional
			"C[C@H](N)C(=O)O, S",
			//rule 3
			"C/C=C\\C[C@H](N)C/C=C/C, Z R E",
			"C(/C)=C\\1/C/C(/C1)=C/C, E E",
			//rule 4a
			"C[C@H](F)[C@@H](F)[C@H](O)[C@H](F)[C@@H](C)F, S S R S R",
			//rule 4b
			"O[C@H]1CC[C@H]([C@H](C)Cl)CC1, S r S",
			//rule 5
			"CC[C@@H](O)[C@H](O)[C@@H](O)CC, R r S",
			"CC[C@@H](O)[C@@H](O)[C@@H](O)CC, R s S",
			"O[C@H]1CC[C@H](C)CC1, r r",
			"O[C@H]1CC[C@@H](C)CC1, s s",
			"C/C=C1/CC[C@H](C)CC1, seqTrans S",
			//rule 6
			"C1CO[C@]2(C1)CCCO2, S",
			//not stereocentres
			"CC[C@@H](O)[C@H](O)[C@H](O)CC, R NONE R",
			"C[C@H]1CCCCC1, NONE"
	})
	public void testDescriptors(String smiles, String expectedDescriptors) throws StructureBuildingException {
		Fragment fragment = buildFragment(smiles);
		CipLabeller labeller = new CipLabeller(fragment.getAtomList(), fragment.getBondSet());
		List<String> descriptors = new ArrayList<>();
		for (Atom atom : fragment.getAtomList()) {
			if (labeller.getConfiguration(atom) != 0) {
				descriptors.add(labeller.getDescriptor(atom).toString());
			}
			for (Bond bond : atom.getBonds()) {
				if (bond.getFromAtom() == atom && labeller.getConfiguration(bond) != 0) {
					descriptors.add(labeller.getDescriptor(bond).toString());
				}
			}
		}
		assertEquals(expectedDescriptors, String.join(" ", descriptors));
	}

	@Test
	public void testDependentOnUnspecifiedStereochemistry() throws StructureBuildingException {
		Fragment fragment = buildFragment("CC[C@@H](O)[C@H](O)C(O)CC");
		CipLabeller labeller = new CipLabeller(fragment.getAtomList(), fragment.getBondSet());
		assertEquals(Descriptor.R, labeller.getDescriptor(fragment.getAtomList().get(2)));
		assertEquals(Descriptor.UNDETERMINED, labeller.getDescriptor(fragment.getAtomList().get(4)));
	}

	@Test
	public void testLigandOrder() throws StructureBuildingException {
		Fragment fragment = buildFragment("C/C=C\\C[C@H](N)C/C=C/C");
		List<Atom> atoms = fragment.getAtomList();
		CipLabeller labeller = new CipLabeller(atoms, fragment.getBondSet());
		List<Atom> ligands = labeller.getLigandsInCipOrder(atoms.get(4), null);
		assertEquals(4, ligands.size());
		assertEquals(ChemEl.H, ligands.get(0).getElement());
		assertEquals(atoms.get(6), ligands.get(1));//towards E double bond
		assertEquals(atoms.get(3), ligands.get(2));//towards Z double bond
		assertEquals(atoms.get(5), ligands.get(3));
		assertEquals(3, labeller.getLigandsInCipOrder(atoms.get(4), atoms.get(5)).size());
	}

	@Test
	public void testLigandOrderOfEquivalentLigands() throws StructureBuildingException {
		Fragment fragment = buildFragment("NC1(O)CCC(CCC2CCCCC2)CC1");
		CipLabeller labeller = new CipLabeller(fragment.getAtomList(), fragment.getBondSet());
		assertThrows(CipOrderingException.class, () -> labeller.getLigandsInCipOrder(fragment.getAtomList().get(1), null));
	}

	@Test
	public void testTimeSpentIsLimited() {
		String name = "(1r,4r)-1,4-bis{4-[(1r,4r)-4-{4-[(1r,4r)-4-methylcyclohexyl]phenyl}cyclohexyl]phenyl}cyclohexane";
		OpsinResult result = NameToStructure.getInstance().parseChemicalName(name);
		assertEquals(OpsinResult.OPSIN_RESULT_STATUS.FAILURE, result.getStatus());
		assertTrue(result.getMessage().contains("too complex"), result.getMessage());
	}
}
