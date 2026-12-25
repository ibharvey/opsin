package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import static uk.ac.cam.ch.wwmm.opsin.XmlDeclarations.*;

/**
 * Assembles the cyclic (P-25.4.2.1.3) and composite (P-25.4.2.3) bridges of bridged fused ring systems
 * e.g. [1,2]benzeno, (epoxymethano), (ethano[1,2]benzenoetheno)
 */
class FusedRingBridgeBuilder {

	private FusedRingBridgeBuilder() {
	}

	/**
	 * Assigns the attachment locants in front of cyclic bridges to them and
	 * replaces the bracketed parts of each composite bridge by a single bridge element that has the parts as its children
	 * @param subOrRoot
	 * @throws ComponentGenerationException
	 */
	static void combineBridgeParts(Element subOrRoot) throws ComponentGenerationException {
		for (Element bridge : subOrRoot.getChildElements(FUSEDRINGBRIDGE_EL)) {
			if (isCyclicBridge(bridge)) {
				Element locant = OpsinTools.getPreviousSibling(bridge);
				if (locant == null || !locant.getName().equals(LOCANT_EL)) {
					throw new ComponentGenerationException("Attachment locants expected in front of bridge: " + bridge.getValue());
				}
				bridge.addAttribute(new Attribute(LOCANT_ATR, locant.getValue()));
				locant.detach();
			}
		}
		for (Element openBracket : subOrRoot.getChildElements(STRUCTURALOPENBRACKET_EL)) {
			List<Element> parts = new ArrayList<>();
			Element next = OpsinTools.getNextSibling(openBracket);
			while (next != null && next.getName().equals(FUSEDRINGBRIDGE_EL)) {
				parts.add(next);
				next = OpsinTools.getNextSibling(next);
			}
			if (!parts.isEmpty() && next != null && next.getName().equals(STRUCTURALCLOSEBRACKET_EL)) {
				Element compositeBridge = new GroupingEl(FUSEDRINGBRIDGE_EL);
				for (Element part : parts) {
					part.detach();
					compositeBridge.addChild(part);
				}
				OpsinTools.insertBefore(openBracket, compositeBridge);
				openBracket.detach();
				next.detach();
			}
		}
	}

	/**
	 * Builds a bridge. The first and last OutAtom are respectively for the first and last cited attachment locant
	 * @param state
	 * @param bridge
	 * @param groupEl The ring system to be bridged
	 * @return
	 * @throws StructureBuildingException
	 */
	static Fragment buildBridge(BuildState state, Element bridge, Element groupEl) throws StructureBuildingException {
		if (bridge.getChildCount() == 0) {
			return buildSimpleBridge(state, bridge, groupEl);
		}
		Fragment compositeBridge = null;
		for (Element part : bridge.getChildElements()) {
			Fragment partFrag = buildSimpleBridge(state, part, groupEl);
			if (partFrag.getOutAtomCount() != 2) {
				throw new StructureBuildingException("Part of composite bridge is not divalent: " + part.getValue());
			}
			if (compositeBridge == null) {
				compositeBridge = partFrag;
				continue;
			}
			OutAtom end = compositeBridge.getOutAtom(1);
			OutAtom start = partFrag.getOutAtom(0);
			if (end.getValency() != start.getValency()) {
				throw new StructureBuildingException("Parts of composite bridge cannot be connected: " + bridge.getValue());
			}
			compositeBridge.removeOutAtom(end);
			partFrag.removeOutAtom(start);
			state.fragManager.createBond(end.getAtom(), start.getAtom(), end.getValency());
			state.fragManager.incorporateFragment(partFrag, compositeBridge);
		}
		return compositeBridge;
	}

	private static Fragment buildSimpleBridge(BuildState state, Element bridge, Element groupEl) throws StructureBuildingException {
		String smiles = bridge.getAttributeValue(VALUE_ATR);
		if (!isCyclicBridge(bridge)) {
			return state.fragManager.buildSMILES(smiles, groupEl, NONE_LABELS_VAL);
		}
		Fragment frag = state.fragManager.buildSMILES(smiles, groupEl, bridge.getAttributeValue(LABELS_ATR));
		String[] locants = bridge.getAttributeValue(LOCANT_ATR).split(",");
		if (locants.length != 2 || locants[0].equals(locants[1])) {
			throw new StructureBuildingException("Two attachment locants expected for bridge: " + bridge.getValue());
		}
		for (String locant : locants) {
			Atom atom = frag.getAtomByLocantOrThrow(locant);
			if (atom.getElement() == ChemEl.O || atom.getElement() == ChemEl.S || atom.getBondCount() > 2) {
				throw new StructureBuildingException("Bridge: " + bridge.getValue() + " cannot be attached through position " + locant);
			}
			frag.addOutAtom(atom, 1, true);
		}
		for (Atom atom : frag) {
			atom.clearLocants();//the atoms will be numbered as part of the bridged system
		}
		return frag;
	}

	/**
	 * Lists the atoms of a bridge in the order in which they are numbered, or returns null if this is not known.
	 * Atoms are numbered from the end attached to the bridgehead with the highest locant towards the other end (P-25.4.4).
	 * In a cyclic bridge the numbering carries on around the ring in the direction that gives low locants to the heteroatoms,
	 * and then to the atom at the other end. The order is not determined for cyclic bridges that are fused ring systems
	 * or part of a composite bridge.
	 * @param bridge
	 * @param bridgeAtoms
	 * @param firstEnd The atom that was attached using the first cited locant
	 * @param lastEnd The atom that was attached using the last cited locant
	 * @param startFromLast Whether the last cited end is attached to the bridgehead with the highest locant
	 * @return
	 */
	static List<Atom> getAtomsInNumberingOrder(Element bridge, List<Atom> bridgeAtoms, Atom firstEnd, Atom lastEnd, boolean startFromLast) {
		boolean containsCyclicPart = isCyclicBridge(bridge);
		for (Element part : bridge.getChildElements()) {
			containsCyclicPart |= isCyclicBridge(part);
		}
		if (!containsCyclicPart) {
			List<Atom> atoms = new ArrayList<>(bridgeAtoms);
			if (startFromLast) {
				Collections.reverse(atoms);
			}
			return atoms;
		}
		if (bridge.getChildCount() > 0) {
			return null;
		}
		for (Atom atom : bridgeAtoms) {
			if (countNeighbours(atom, bridgeAtoms) != 2) {
				return null;
			}
		}
		Atom start = startFromLast ? lastEnd : firstEnd;
		Atom end = startFromLast ? firstEnd : lastEnd;
		List<Atom> bestOrder = null;
		for (Atom neighbour : start.getAtomNeighbours()) {
			if (bridgeAtoms.contains(neighbour)) {
				List<Atom> order = getAtomsAroundRing(start, neighbour, bridgeAtoms);
				if (bestOrder == null || compareOrders(order, bestOrder, end) < 0) {
					bestOrder = order;
				}
			}
		}
		return bestOrder;
	}

	private static List<Atom> getAtomsAroundRing(Atom start, Atom second, List<Atom> bridgeAtoms) {
		List<Atom> atoms = new ArrayList<>();
		atoms.add(start);
		Atom current = second;
		while (current != null) {
			atoms.add(current);
			Atom next = null;
			for (Atom neighbour : current.getAtomNeighbours()) {
				if (bridgeAtoms.contains(neighbour) && !atoms.contains(neighbour)) {
					next = neighbour;
					break;
				}
			}
			current = next;
		}
		return atoms;
	}

	/**
	 * Applies the criteria of P-25.4.4.1. A negative value indicates that order1 is preferred
	 * @param order1
	 * @param order2
	 * @param end
	 * @return
	 */
	private static int compareOrders(List<Atom> order1, List<Atom> order2, Atom end) {
		for (int i = 0; i < order1.size(); i++) {
			boolean isHeteroatom1 = order1.get(i).getElement() != ChemEl.C;
			boolean isHeteroatom2 = order2.get(i).getElement() != ChemEl.C;
			if (isHeteroatom1 != isHeteroatom2) {
				return isHeteroatom1 ? -1 : 1;
			}
		}
		return order1.indexOf(end) - order2.indexOf(end);
	}

	private static int countNeighbours(Atom atom, List<Atom> bridgeAtoms) {
		int count = 0;
		for (Atom neighbour : atom.getAtomNeighbours()) {
			if (bridgeAtoms.contains(neighbour)) {
				count++;
			}
		}
		return count;
	}

	private static boolean isCyclicBridge(Element bridge) {
		return bridge.getAttribute(LABELS_ATR) != null && !ALKANESTEM_SUBTYPE_VAL.equals(bridge.getAttributeValue(SUBTYPE_ATR));
	}
}
