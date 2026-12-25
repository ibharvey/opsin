package uk.ac.cam.ch.wwmm.opsin;

import static uk.ac.cam.ch.wwmm.opsin.XmlDeclarations.*;

import java.util.ArrayList;
import java.util.List;

/**
 * Handles the fusion of a mancude ring to a natural product (IUPAC 2013 P-101.5.1) e.g. benzo[2,3]-5alpha-androstane
 *
 * Unlike systematic fusion nomenclature the natural product keeps its own locants and saturation, with the atoms of the
 * attached component having primed locants. Hence the bond of the natural product is described by its locants rather than a letter
 */
class NaturalProductFusion {

	/**
	 * Is this the fusion of a single component to a natural product, with the natural product's locants used in the fusion descriptor
	 * @param groups The groups in the fused ring system
	 * @return
	 */
	static boolean isNaturalProductFusion(List<Element> groups) {
		Element naturalProduct = groups.get(groups.size() - 1);
		if (groups.size() != 2 || !RING_TYPE_VAL.equals(naturalProduct.getAttributeValue(TYPE_ATR)) || !BIOCHEMICAL_SUBTYPE_VAL.equals(naturalProduct.getAttributeValue(SUBTYPE_ATR))) {
			return false;
		}
		Element fusion = OpsinTools.getNextSibling(groups.get(0));
		return fusion != null && fusion.getName().equals(FUSION_EL) && fusion.getValue().substring(1, fusion.getValue().length() - 1).matches("[0-9',:a]+");
	}

	/**
	 * Merges the component into the natural product
	 * @param state
	 * @param component
	 * @param naturalProduct
	 * @throws StructureBuildingException
	 */
	static void fuse(BuildState state, Element component, Element naturalProduct) throws StructureBuildingException {
		Fragment componentFrag = component.getFrag();
		Fragment naturalProductFrag = naturalProduct.getFrag();
		Element fusion = OpsinTools.getNextSibling(component);
		String[] descriptor = fusion.getValue().substring(1, fusion.getValue().length() - 1).split(":");

		FragmentTools.relabelLocants(componentFrag.getAtomList(), "'");
		String[] componentLocants;
		if (descriptor.length == 1) {//locants of the component omitted
			if (!FragmentTools.allAtomsInRingAreIdentical(componentFrag)) {
				throw new StructureBuildingException("Locants of the attached component are required in: " + fusion.getValue());
			}
			componentLocants = new String[]{"1'", "2'"};
		}
		else {
			componentLocants = descriptor[0].split(",");
		}
		String[] naturalProductLocants = descriptor[descriptor.length - 1].split(",");
		if (descriptor.length > 2 || componentLocants.length != 2 || naturalProductLocants.length != 2) {
			throw new StructureBuildingException("Only the fusion of a single bond to a natural product is supported: " + fusion.getValue());
		}

		Atom[] componentAtoms = new Atom[2];
		Atom[] naturalProductAtoms = new Atom[2];
		for (int i = 0; i < 2; i++) {
			componentAtoms[i] = componentFrag.getAtomByLocantOrThrow(componentLocants[i]);
			naturalProductAtoms[i] = naturalProductFrag.getAtomByLocantOrThrow(naturalProductLocants[i]);
			if (componentAtoms[i].getElement() != ChemEl.C || naturalProductAtoms[i].getElement() != ChemEl.C
					|| componentAtoms[i].getBondCount() != 2 || naturalProductAtoms[i].getBondCount() != 2 || !naturalProductAtoms[i].getAtomIsInACycle()) {
				throw new StructureBuildingException("Fusion to a natural product is only supported at unsubstituted carbon atoms: " + fusion.getValue());
			}
		}
		if (componentAtoms[0].getBondToAtom(componentAtoms[1]) == null
				|| naturalProductAtoms[0].getBondToAtomOrThrow(naturalProductAtoms[1]).getOrder() != 1) {
			throw new StructureBuildingException("Unable to interpret fusion descriptor: " + fusion.getValue());
		}

		state.fragManager.incorporateFragment(componentFrag, naturalProductFrag);
		for (int i = 0; i < 2; i++) {
			for (Bond bond : new ArrayList<>(componentAtoms[i].getBonds())) {
				Atom neighbour = bond.getOtherAtom(componentAtoms[i]);
				if (neighbour != componentAtoms[1 - i]) {
					state.fragManager.createBond(naturalProductAtoms[i], neighbour, bond.getOrder());
				}
			}
			if (componentAtoms[i].hasSpareValency()) {
				naturalProductAtoms[i].setSpareValency(true);
			}
		}
		for (Atom componentAtom : componentAtoms) {
			state.fragManager.removeAtomAndAssociatedBonds(componentAtom);
		}
		CycleDetector.assignWhetherAtomsAreInCycles(naturalProductFrag);
		fusion.detach();
		component.detach();
	}
}
