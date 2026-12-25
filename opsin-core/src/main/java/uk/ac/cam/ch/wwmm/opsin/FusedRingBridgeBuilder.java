package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Deque;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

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
	 * In a cyclic bridge the numbering then carries on around the ring. The order is not determined for cyclic bridges
	 * where heteroatoms or fusion atoms have to be considered, or that are part of a composite bridge.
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
			if (atom.getElement() != ChemEl.C || countNeighbours(atom, bridgeAtoms) != 2) {
				return null;
			}
		}
		Atom start = startFromLast ? lastEnd : firstEnd;
		Atom end = startFromLast ? firstEnd : lastEnd;
		List<Atom> atoms = getShortestPath(start, end, bridgeAtoms);
		Atom current = end;
		while (current != null) {
			Atom next = null;
			for (Atom neighbour : current.getAtomNeighbours()) {
				if (bridgeAtoms.contains(neighbour) && !atoms.contains(neighbour)) {
					next = neighbour;
					atoms.add(next);
					break;
				}
			}
			current = next;
		}
		return atoms;
	}

	private static List<Atom> getShortestPath(Atom start, Atom end, List<Atom> bridgeAtoms) {
		Map<Atom, Atom> previous = new HashMap<>();
		previous.put(start, null);
		Deque<Atom> toVisit = new ArrayDeque<>();
		toVisit.add(start);
		while (!previous.containsKey(end)) {
			Atom atom = toVisit.removeFirst();
			for (Atom neighbour : atom.getAtomNeighbours()) {
				if (bridgeAtoms.contains(neighbour) && !previous.containsKey(neighbour)) {
					previous.put(neighbour, atom);
					toVisit.add(neighbour);
				}
			}
		}
		List<Atom> path = new ArrayList<>();
		for (Atom atom = end; atom != null; atom = previous.get(atom)) {
			path.add(atom);
		}
		Collections.reverse(path);
		return path;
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
