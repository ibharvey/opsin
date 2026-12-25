package uk.ac.cam.ch.wwmm.opsin;

import static uk.ac.cam.ch.wwmm.opsin.XmlDeclarations.*;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Applies the prefixes that modify the skeleton or configuration of a natural product parent (IUPAC 2013 P-101.3 and P-101.8)
 * i.e. nor, homo, cyclo, seco, apo, abeo, retro, des, epi and ent
 *
 * The parent's fragment is edited immediately after its creation, hence the locants in the rest of the name refer to the modified skeleton.
 * The configuration of the parent is retained, with alpha/beta prefixes in front of the parent describing the parent before modification
 * e.g. the 5alpha in 3alpha,5-cyclo-5alpha-pregnane
 */
class SkeletalModifier {

	private static final Pattern MATCH_ENT = Pattern.compile("ent-");
	private static final Pattern MATCH_INDICATED_HYDROGEN = Pattern.compile("((?:[1-9][0-9]*[a-g]?'*h,)*[1-9][0-9]*[a-g]?'*h)-");
	private static final Pattern MATCH_DES = Pattern.compile("des-([a-d](?:,[a-d])*)-?");
	private static final Pattern MATCH_MODIFICATION = Pattern.compile("(?:\\(([^()]*)h\\)-?)?((?:[^-]|->)*?)-?(di|tri|tetra|penta|hexa)?(nor|homo|cyclo|seco|apo|abeo|retro|epi)-?");
	private static final List<String> MULTIPLIERS = Arrays.asList(null, null, "di", "tri", "tetra", "penta", "hexa");
	private static final Pattern MATCH_HOMO_LOCANT = Pattern.compile("([1-9][0-9]*'*)(?:\\(([1-9][0-9]*'*)\\))?([a-g])");
	private static final Pattern MATCH_ALPHABETA_LOCANT = Pattern.compile("([1-9][0-9]*'*[a-g]?)(alpha|beta)?");
	private static final Pattern MATCH_ABEO_LOCANTS = Pattern.compile("([^()]+)\\(([^()]+)->([^()]+)\\)");
	private static final Pattern MATCH_LEADING_INTEGER = Pattern.compile("([1-9][0-9]*)('*)");

	private final FragmentManager fragManager;
	private final Element group;
	private final Fragment frag;

	/**The perimeter that defines the meaning of alpha/beta, or null if the parent does not support these*/
	private final List<String> ringOrder;

	/**The most recently inserted atom for homo prefixes using the same position e.g. 17a in 17a,17b-dihomo*/
	private final Map<String, Atom> positionToInsertedAtom = new HashMap<>();
	private final Map<String, Atom> positionToFarAtom = new HashMap<>();

	/**Atoms for which the name gives alpha/beta, as opposed to the configuration being implied by the parent*/
	private final Set<Atom> atomsWithExplicitConfiguration = new HashSet<>();
	private boolean atomsChanged = false;

	private SkeletalModifier(FragmentManager fragManager, Element group) {
		this.fragManager = fragManager;
		this.group = group;
		this.frag = group.getFrag();
		String order = group.getAttributeValue(ALPHABETACLOCKWISEATOMORDERING_ATR);
		this.ringOrder = order == null ? null : new ArrayList<>(Arrays.asList(order.split("/")));
	}

	/**
	 * The modifications are initially in a substituent of their own. Moves them in front of the natural product they modify
	 * @param parse
	 * @throws ComponentGenerationException
	 */
	static void moveModificationsToNaturalProducts(Element parse) throws ComponentGenerationException {
		List<Element> modifications = OpsinTools.getDescendantElementsWithTagName(parse, SKELETALMODIFICATION_EL);
		Set<Element> substituents = new LinkedHashSet<>();
		for (Element modification : modifications) {
			substituents.add(modification.getParent());
		}
		for (Element substituent : substituents) {
			if (substituent.getFirstChildElement(GROUP_EL) != null) {
				throw new ComponentGenerationException("Skeletal modification prefix in unexpected position");
			}
			List<Element> children = substituent.getChildElements();
			Element modification = substituent.getFirstChildElement(SKELETALMODIFICATION_EL);
			String value = modification.getValue().toLowerCase(Locale.ROOT);
			Element target = OpsinTools.getNextSibling(substituent);
			Matcher entMatcher = MATCH_ENT.matcher(value);
			if (entMatcher.lookingAt()) {
				if (OpsinTools.getPreviousSibling(substituent) != null || OpsinTools.getPreviousSibling(modification) != null) {
					throw new ComponentGenerationException("ent- must be cited at the front of the name as it applies to all of the stereochemistry");
				}
				if (entMatcher.end() == value.length()) {
					target = findOnlyNaturalProduct(target);
				}
			}
			if (target == null || !isModifiableGroup(target.getFirstChildElement(GROUP_EL))) {
				throw new ComponentGenerationException("Skeletal modification prefix must be directly in front of a natural product");
			}
			for (int i = 0; i < children.size(); i++) {
				Element child = children.get(i);
				child.detach();
				target.insertChild(child, i);
			}
			Matcher indicatedHydrogenMatcher = MATCH_INDICATED_HYDROGEN.matcher(value).region(entMatcher.lookingAt() ? entMatcher.end() : 0, value.length());
			if (indicatedHydrogenMatcher.lookingAt()) {//e.g. 1H-4-normorphinan
				modification.setValue(value.substring(0, indicatedHydrogenMatcher.start()) + value.substring(indicatedHydrogenMatcher.end()));
				OpsinTools.insertAfter(modification, new TokenEl(INDICATEDHYDROGEN_EL, indicatedHydrogenMatcher.group(1).toUpperCase(Locale.ROOT)));
			}
			substituent.detach();
		}
	}

	private static Element findOnlyNaturalProduct(Element subOrRoot) throws ComponentGenerationException {
		Element naturalProduct = null;
		for (Element current = subOrRoot; current != null; current = OpsinTools.getNextSibling(current)) {
			if (isModifiableGroup(current.getFirstChildElement(GROUP_EL))) {
				if (naturalProduct != null) {
					throw new ComponentGenerationException("Unclear which natural product is modified by ent-");
				}
				naturalProduct = current;
			}
		}
		return naturalProduct;
	}

	private static boolean isModifiableGroup(Element group) {
		return group != null && RING_TYPE_VAL.equals(group.getAttributeValue(TYPE_ATR)) && BIOCHEMICAL_SUBTYPE_VAL.equals(group.getAttributeValue(SUBTYPE_ATR));
	}

	/**
	 * Applies any modifications in front of the group to its fragment
	 * @param state
	 * @param group
	 * @throws StructureBuildingException
	 */
	static void applyModifications(BuildState state, Element group) throws StructureBuildingException {
		List<Element> modifications = new ArrayList<>();
		List<Element> alphaBetaEls = new ArrayList<>();
		for (Element el = OpsinTools.getPreviousSibling(group); el != null; el = OpsinTools.getPreviousSibling(el)) {
			if (el.getName().equals(SKELETALMODIFICATION_EL)) {
				modifications.add(el);
			}
			else if (modifications.isEmpty() && el.getName().equals(STEREOCHEMISTRY_EL) && ALPHA_OR_BETA_TYPE_VAL.equals(el.getAttributeValue(TYPE_ATR))) {
				alphaBetaEls.add(el);
			}
		}
		if (modifications.isEmpty()) {
			return;
		}
		SkeletalModifier modifier = new SkeletalModifier(state.fragManager, group);
		for (Element alphaBetaEl : alphaBetaEls) {
			if (modifier.applyParentConfiguration(alphaBetaEl.getAttributeValue(LOCANT_ATR), alphaBetaEl.getAttributeValue(VALUE_ATR))) {
				alphaBetaEl.detach();
			}
		}
		boolean ent = false;
		List<String> hydrogenConfigurations = new ArrayList<>();
		for (Element modification : modifications) {//from nearest the parent
			String value = modification.getValue().toLowerCase(Locale.ROOT);
			Matcher entMatcher = MATCH_ENT.matcher(value);
			if (entMatcher.lookingAt()) {
				ent = true;
				value = value.substring(entMatcher.end());
			}
			modifier.applyModifications(value, hydrogenConfigurations);
			modification.detach();
		}
		modifier.finish(hydrogenConfigurations, ent);
	}

	/**
	 * Applies the modifications from right to left i.e. starting with the one nearest the parent
	 * @param modifications e.g. 9,10-seco-4a-homo-
	 * @param hydrogenConfigurations
	 * @throws StructureBuildingException
	 */
	private void applyModifications(String modifications, List<String> hydrogenConfigurations) throws StructureBuildingException {
		if (modifications.isEmpty()) {
			return;
		}
		Matcher desMatcher = MATCH_DES.matcher(modifications);
		if (desMatcher.lookingAt()) {
			applyModifications(modifications.substring(desMatcher.end()), hydrogenConfigurations);
			for (String ring : desMatcher.group(1).split(",")) {
				des(ring.charAt(0));
			}
			return;
		}
		Matcher m = MATCH_MODIFICATION.matcher(modifications);
		if (!m.lookingAt()) {
			throw new StructureBuildingException("Unexpected skeletal modification: " + modifications);
		}
		applyModifications(modifications.substring(m.end()), hydrogenConfigurations);
		if (m.group(1) != null) {
			hydrogenConfigurations.addAll(Arrays.asList(m.group(1).split("h?,")));
		}
		String locants = m.group(2);
		String type = m.group(4);
		boolean usesPairs = type.equals("cyclo") || type.equals("seco");
		String[] terms = usesPairs ? locants.split(":") : locants.split(",");
		if (type.equals("abeo") || type.equals("retro")) {
			terms = new String[]{locants};
		}
		int expectedTerms = m.group(3) == null ? 1 : MULTIPLIERS.indexOf(m.group(3));
		if (terms.length != expectedTerms) {
			throw new StructureBuildingException("Mismatch between number of locants and multiplier in: " + m.group());
		}
		for (String term : terms) {
			if (type.equals("nor")) {
				nor(term);
			}
			else if (type.equals("homo")) {
				homo(term);
			}
			else if (type.equals("cyclo")) {
				cyclo(term);
			}
			else if (type.equals("seco")) {
				seco(term);
			}
			else if (type.equals("apo")) {
				apo(term);
			}
			else if (type.equals("abeo")) {
				abeo(term);
			}
			else if (type.equals("retro")) {
				retro(term);
			}
			else {
				epi(term);
			}
		}
	}

	private void finish(List<String> hydrogenConfigurations, boolean ent) throws StructureBuildingException {
		CycleDetector.assignWhetherAtomsAreInCycles(frag);
		for (String hydrogenConfiguration : hydrogenConfigurations) {
			Matcher m = MATCH_ALPHABETA_LOCANT.matcher(hydrogenConfiguration);
			if (!m.matches() || m.group(2) == null) {
				throw new StructureBuildingException("Unexpected hydrogen configuration: " + hydrogenConfiguration);
			}
			Atom atom = frag.getAtomByLocantOrThrow(m.group(1));
			AtomParity parity = StructureBuildingMethods.calculateSubstitutableHydrogenAtoms(atom) == 1 ? determineParity(atom, AtomParity.hydrogen, m.group(2)) : null;
			if (parity == null) {
				throw new StructureBuildingException("The orientation of a hydrogen could not be interpreted at position " + m.group(1));
			}
			setParityCheckingForContradiction(atom, parity);
		}
		if (ent) {
			for (Atom atom : frag) {
				if (atom.getAtomParity() != null) {
					atom.getAtomParity().setParity(-atom.getAtomParity().getParity());
				}
			}
			group.addAttribute(new Attribute(ENANTIOMER_ATR, "yes"));
		}
		if (ringOrder != null) {
			group.getAttribute(ALPHABETACLOCKWISEATOMORDERING_ATR).setValue(StringTools.stringListToString(ringOrder, "/"));
		}
		if (atomsChanged) {
			//this uses the positions of atoms in the unmodified fragment
			Attribute suffixAppliesToByDefault = group.getAttribute(SUFFIXAPPLIESTOBYDEFAULT_ATR);
			if (suffixAppliesToByDefault != null) {
				group.removeAttribute(suffixAppliesToByDefault);
			}
		}
	}

	/**
	 * Applies e.g. 5alpha to the parent prior to its modification
	 * @param locant
	 * @param alphaOrBeta
	 * @return false if the descriptor does not describe a stereocentre of the unmodified parent
	 * @throws StructureBuildingException
	 */
	private boolean applyParentConfiguration(String locant, String alphaOrBeta) throws StructureBuildingException {
		Atom atom = frag.getAtomByLocant(locant);
		if (atom == null || alphaOrBeta.equals("xi")) {
			return false;
		}
		int hydrogenCount = StructureBuildingMethods.calculateSubstitutableHydrogenAtoms(atom);
		if (atom.hasSpareValency() || atom.getBondCount() + hydrogenCount != 4 || hydrogenCount > 1) {
			return false;
		}
		Atom interiorAtom = findInteriorNeighbour(atom);
		Atom designatedAtom = null;
		if (interiorAtom == null || hydrogenCount == 0) {
			for (Atom neighbour : atom.getAtomNeighbours()) {
				if (neighbour != interiorAtom && !areAdjacentInRingOrder(atom, neighbour)) {
					designatedAtom = neighbour;
				}
			}
		}
		else {
			designatedAtom = AtomParity.hydrogen;
		}
		AtomParity parity = designatedAtom == null ? null : determineParity(atom, designatedAtom, alphaOrBeta);
		if (parity == null) {
			return false;
		}
		setParityCheckingForContradiction(atom, parity);
		return true;
	}

	/**
	 * Removes a CH2, CH3 or unsubstituted ring atom
	 */
	private void nor(String locant) throws StructureBuildingException {
		Atom atom = getCarbon(locant);
		List<Atom> neighbours = atom.getAtomNeighbours();
		if (neighbours.isEmpty() || neighbours.size() > 2) {
			throw new StructureBuildingException("nor cannot remove the atom at position " + locant + " as it is a branching point");
		}
		for (Bond bond : atom.getBonds()) {
			if (bond.getOrder() != 1) {
				throw new StructureBuildingException("nor cannot remove the atom at position " + locant + " as it is involved in a localised double bond");
			}
		}
		if (neighbours.size() == 2) {
			Atom a1 = neighbours.get(0);
			Atom a2 = neighbours.get(1);
			if (a1.getBondToAtom(a2) != null) {
				throw new StructureBuildingException("nor cannot remove an atom from a 3-membered ring");
			}
			removeAtom(atom);
			fragManager.createBond(a1, a2, 1);
			replaceNeighbour(a1, atom, a2);
			replaceNeighbour(a2, atom, a1);
		}
		else {
			removeAtom(atom);
			replaceNeighbour(neighbours.get(0), atom, null);
		}
	}

	/**
	 * Inserts a CH2 (or ring atom capable of forming double bonds)
	 * 17a: the new atom follows position 17. 13(17)a: the new atom is between 13 and 17. b, c etc. follow a
	 */
	private void homo(String locant) throws StructureBuildingException {
		Matcher m = MATCH_HOMO_LOCANT.matcher(locant);
		if (!m.matches()) {
			throw new StructureBuildingException("Unexpected locant for homo prefix: " + locant);
		}
		if (frag.getAtomByLocant(locant) != null) {
			throw new StructureBuildingException("Position " + locant + " is already present");
		}
		String position = m.group(2) == null ? m.group(1) : m.group(1) + "(" + m.group(2) + ")";
		char letter = m.group(3).charAt(0);
		Atom nearAtom;
		Atom farAtom;
		if (letter == 'a') {
			nearAtom = frag.getAtomByLocantOrThrow(m.group(1));
			farAtom = m.group(2) != null ? frag.getAtomByLocantOrThrow(m.group(2)) : findFollowingAtom(nearAtom, m.group(1));
		}
		else {
			String previousLetter = String.valueOf((char) (letter - 1));
			nearAtom = positionToInsertedAtom.get(position);
			farAtom = positionToFarAtom.get(position);
			if (nearAtom == null && m.group(2) != null && hasInsertedAtom(m.group(1), previousLetter)) {
				//letters are unique for each position e.g. 13(14)a,13(17)b
				nearAtom = frag.getAtomByLocantOrThrow(m.group(1));
				farAtom = frag.getAtomByLocantOrThrow(m.group(2));
			}
			else if (nearAtom == null || !nearAtom.hasLocant(position + previousLetter)) {
				throw new StructureBuildingException("Position " + locant + " requires the atom with letter " + previousLetter + " to be present");
			}
		}
		Atom newAtom = fragManager.createAtom(ChemEl.C, frag);
		newAtom.addLocant(locant);
		if (farAtom != null) {
			Bond bond = nearAtom.getBondToAtomOrThrow(farAtom);
			if (bond.getOrder() != 1) {
				throw new StructureBuildingException("homo cannot insert an atom into a localised double bond: " + locant);
			}
			if (nearAtom.hasSpareValency() && farAtom.hasSpareValency()) {
				newAtom.setSpareValency(true);
			}
			insertInRingOrder(newAtom, nearAtom, farAtom);
			fragManager.removeBond(bond);
			fragManager.createBond(nearAtom, newAtom, 1);
			fragManager.createBond(newAtom, farAtom, 1);
			replaceNeighbour(nearAtom, farAtom, newAtom);
			replaceNeighbour(farAtom, nearAtom, newAtom);

			//keep the atoms in a sensible order as this is used to find the other end of e.g. a 4a-ene
			List<Atom> atoms = frag.getAtomList();
			atoms.remove(newAtom);
			atoms.add(atoms.indexOf(farAtom), newAtom);
			frag.reorderAtomCollection(atoms);
		}
		else {
			fragManager.createBond(nearAtom, newAtom, 1);
			replaceNeighbour(nearAtom, AtomParity.hydrogen, newAtom);
		}
		atomsChanged = true;
		positionToInsertedAtom.put(position, newAtom);
		positionToFarAtom.put(position, farAtom);
	}

	private boolean hasInsertedAtom(String position, String letter) {
		for (Atom insertedAtom : positionToInsertedAtom.values()) {
			String locant = insertedAtom.getFirstLocant();
			if (locant.startsWith(position + "(") && locant.endsWith(letter)) {
				return true;
			}
		}
		return false;
	}

	/**
	 * Finds the atom on the other side of the bond that e.g. 17a is inserted into
	 * @param atom
	 * @param locant
	 * @return the atom, or null if the chain ends
	 * @throws StructureBuildingException if there is more than one possibility
	 */
	private Atom findFollowingAtom(Atom atom, String locant) throws StructureBuildingException {
		List<Atom> neighbours = atom.getAtomNeighbours();
		if (neighbours.size() == 1) {
			return null;
		}
		int position = getInteger(locant);
		List<Atom> candidates = new ArrayList<>();
		List<Atom> higherCandidates = new ArrayList<>();
		for (Atom neighbour : neighbours) {
			int neighbourPosition = getInteger(neighbour.getFirstLocant());
			if (neighbourPosition == position - 1) {
				continue;
			}
			candidates.add(neighbour);
			if (neighbourPosition > position) {
				higherCandidates.add(neighbour);
			}
		}
		if (!atom.getAtomIsInACycle() && !higherCandidates.isEmpty()) {
			candidates = higherCandidates;
		}
		if (candidates.size() != 1) {
			throw new StructureBuildingException("Position of the atom inserted by homo is ambiguous. Both locants of the bond should be used i.e. " + locant + "(x)a");
		}
		return candidates.get(0);
	}

	private static int getInteger(String locant) {
		if (locant != null) {
			Matcher m = MATCH_LEADING_INTEGER.matcher(locant);
			if (m.lookingAt()) {
				return Integer.parseInt(m.group(1));
			}
		}
		return -1;
	}

	/**
	 * Forms a bond between two atoms of the parent. The direction of the new bond may be given by alpha/beta
	 */
	private void cyclo(String locants) throws StructureBuildingException {
		String[] terms = splitPair(locants);
		Atom[] atoms = new Atom[2];
		String[] directions = new String[2];
		for (int i = 0; i < 2; i++) {
			Matcher m = MATCH_ALPHABETA_LOCANT.matcher(terms[i]);
			if (!m.matches()) {
				throw new StructureBuildingException("Unexpected locant for cyclo prefix: " + terms[i]);
			}
			atoms[i] = frag.getAtomByLocantOrThrow(m.group(1));
			directions[i] = m.group(2);
			if (atoms[i].hasSpareValency() || StructureBuildingMethods.calculateSubstitutableHydrogenAtoms(atoms[i]) < 1) {
				throw new StructureBuildingException("cyclo cannot form a bond at position " + m.group(1));
			}
		}
		if (atoms[0] == atoms[1] || atoms[0].getBondToAtom(atoms[1]) != null) {
			throw new StructureBuildingException("cyclo requires two atoms that are not already bonded");
		}
		boolean threeMemberedRing = haveCommonNeighbour(atoms[0], atoms[1]);
		fragManager.createBond(atoms[0], atoms[1], 1);
		for (int i = 0; i < 2; i++) {
			Atom otherAtom = atoms[1 - i];
			replaceNeighbour(atoms[i], AtomParity.hydrogen, otherAtom);
			if (directions[i] != null) {
				AtomParity parity = determineParity(atoms[i], otherAtom, directions[i]);
				if (parity == null) {
					throw new StructureBuildingException("The direction of the bond formed by cyclo could not be interpreted at position " + terms[i]);
				}
				setParityCheckingForContradiction(atoms[i], parity);
			}
		}
		if (threeMemberedRing) {
			//the two bonds of a three-membered ring are on the same face e.g. 3alpha,5-cyclo-5alpha-androstane
			String direction1 = determineDirectionOfBond(atoms[0], atoms[1]);
			String direction2 = determineDirectionOfBond(atoms[1], atoms[0]);
			if (direction1 != null && direction2 != null && !direction1.equals(direction2)) {
				throw new StructureBuildingException("The bond formed by cyclo completes a three-membered ring, so cannot be alpha at one position and beta at the other: " + locants);
			}
		}
	}

	private static boolean haveCommonNeighbour(Atom a1, Atom a2) {
		for (Atom neighbour : a1.getAtomNeighbours()) {
			if (neighbour.getBondToAtom(a2) != null) {
				return true;
			}
		}
		return false;
	}

	/**
	 * @return alpha/beta for the direction in which the atom's bond to the given neighbour points, or null if this is not defined
	 */
	private String determineDirectionOfBond(Atom atom, Atom neighbour) {
		AtomParity parity = atom.getAtomParity();
		AtomParity alphaParity = determineParity(atom, neighbour, "alpha");
		if (parity == null || alphaParity == null) {
			return null;
		}
		return StereochemistryHandler.checkEquivalencyOfAtomsRefs4AndParity(parity.getAtomRefs4(), parity.getParity(), alphaParity.getAtomRefs4(), alphaParity.getParity()) ? "alpha" : "beta";
	}

	/**
	 * Breaks a ring bond, with hydrogen added to both ends
	 */
	private void seco(String locants) throws StructureBuildingException {
		String[] terms = splitPair(locants);
		Atom a1 = frag.getAtomByLocantOrThrow(terms[0]);
		Atom a2 = frag.getAtomByLocantOrThrow(terms[1]);
		Bond bond = a1.getBondToAtomOrThrow(a2);
		if (a1.hasSpareValency() && a2.hasSpareValency()) {
			throw new StructureBuildingException("seco cannot be applied to a bond of a mancude ring: " + locants);
		}
		fragManager.removeBond(bond);
		if (getConnectedAtoms(a1, null).contains(a2)) {
			replaceNeighbour(a1, a2, null);
			replaceNeighbour(a2, a1, null);
		}
		else {
			throw new StructureBuildingException("seco can only break a ring bond: " + locants);
		}
	}

	/**
	 * Removes everything beyond the given atom of a carotene. Methyl side chains of the atom are not considered to be beyond it.
	 */
	private void apo(String locant) throws StructureBuildingException {
		Atom atom = frag.getAtomByLocantOrThrow(locant);
		Atom centre = frag.getAtomByLocant(locant.endsWith("'") ? "15'" : "15");
		if (centre == null || centre == atom || !frag.hasLocant("15'")) {
			throw new StructureBuildingException("apo is only applicable to carotenes");
		}
		Set<Atom> atomsToRemove = new LinkedHashSet<>();
		int retainedNeighbours = 0;
		for (Atom neighbour : atom.getAtomNeighbours()) {
			Set<Atom> branch = getConnectedAtoms(neighbour, atom);
			if (branch.contains(centre)) {
				retainedNeighbours++;
			}
			else if (branch.size() > 1) {
				atomsToRemove.addAll(branch);
			}
		}
		if (retainedNeighbours != 1 || atomsToRemove.isEmpty()) {
			throw new StructureBuildingException("apo cannot be applied at position " + locant);
		}
		List<Atom> neighbours = atom.getAtomNeighbours();
		for (Atom atomToRemove : atomsToRemove) {
			removeAtom(atomToRemove);
		}
		for (Atom neighbour : neighbours) {
			if (atomsToRemove.contains(neighbour)) {
				replaceNeighbour(atom, neighbour, null);
			}
		}
	}

	/**
	 * x(y->z): the bond from x to y migrates to z
	 */
	private void abeo(String locants) throws StructureBuildingException {
		Matcher m = MATCH_ABEO_LOCANTS.matcher(locants);
		if (!m.matches()) {
			throw new StructureBuildingException("Unexpected locants for abeo prefix: " + locants);
		}
		Atom x = frag.getAtomByLocantOrThrow(m.group(1));
		Atom y = frag.getAtomByLocantOrThrow(m.group(2));
		Atom z = frag.getAtomByLocantOrThrow(m.group(3));
		Bond bond = x.getBondToAtomOrThrow(y);
		if (bond.getOrder() != 1 || x.hasSpareValency() || y.hasSpareValency() || z.hasSpareValency()
				|| x == z || x.getBondToAtom(z) != null || StructureBuildingMethods.calculateSubstitutableHydrogenAtoms(z) < 1) {
			throw new StructureBuildingException("abeo cannot be applied with locants: " + locants);
		}
		fragManager.removeBond(bond);
		fragManager.createBond(x, z, 1);
		replaceNeighbour(x, y, z);
		replaceNeighbour(y, x, null);
		z.setAtomParity(null);//the direction of the migrated bond has to be specified e.g. (3alphaH)
		if (getConnectedAtoms(z, null).size() != frag.getAtomCount()) {
			throw new StructureBuildingException("abeo cannot be applied with locants: " + locants);
		}
		if (ringOrder != null) {
			String yLocant = y.getFirstLocant();
			if (areAdjacentInRingOrder(x, y) && areAdjacentInRingOrder(y, z)) {
				ringOrder.removeAll(Collections.singleton(yLocant));//no longer on the perimeter
			}
		}
	}

	/**
	 * Shifts by one position the bonds of the polyene between the given positions. The first position loses a hydrogen and the second gains one
	 */
	private void retro(String locants) throws StructureBuildingException {
		String[] terms = splitPair(locants);
		Atom from = frag.getAtomByLocantOrThrow(terms[0]);
		Atom to = frag.getAtomByLocantOrThrow(terms[1]);
		if (from.hasSpareValency() || to.hasSpareValency() || StructureBuildingMethods.calculateSubstitutableHydrogenAtoms(from) < 1) {
			throw new StructureBuildingException("retro cannot be applied to positions: " + locants);
		}
		List<List<Bond>> paths = new ArrayList<>();
		findAlternatingPaths(from, to, 1, new ArrayList<Bond>(), new HashSet<>(Collections.singleton(from)), paths);
		if (paths.size() != 1) {
			throw new StructureBuildingException("retro requires a polyene between the positions: " + locants);
		}
		List<Bond> path = paths.get(0);
		for (Bond bond : path) {
			bond.setOrder(bond.getOrder() == 1 ? 2 : 1);
			bond.setBondStereo(null);
			bond.getFromAtom().setAtomParity(null);
			bond.getToAtom().setAtomParity(null);
		}
	}

	private static void findAlternatingPaths(Atom atom, Atom end, int expectedOrder, List<Bond> path, Set<Atom> visited, List<List<Bond>> paths) {
		if (atom == end) {
			if (expectedOrder == 1) {//last bond was a double bond
				paths.add(new ArrayList<>(path));
			}
			return;
		}
		for (Bond bond : atom.getBonds()) {
			Atom next = bond.getOtherAtom(atom);
			if (bond.getOrder() != expectedOrder || next.hasSpareValency() || !visited.add(next)) {
				continue;
			}
			path.add(bond);
			findAlternatingPaths(next, end, 3 - expectedOrder, path, visited, paths);
			path.remove(path.size() - 1);
			visited.remove(next);
		}
	}

	/**
	 * Removes a terminal ring of a steroid, with hydrogen added to the atoms that were shared with the adjacent ring
	 */
	private void des(char ring) throws StructureBuildingException {
		String[] atomsToRemove;
		String[] sharedAtoms;
		if (ring == 'a') {
			atomsToRemove = new String[]{"1", "2", "3", "4"};
			sharedAtoms = new String[]{"5", "10"};
		}
		else if (ring == 'd') {
			atomsToRemove = new String[]{"15", "16", "17"};
			sharedAtoms = new String[]{"14", "13"};
		}
		else {
			throw new StructureBuildingException("des is only supported for the terminal rings of steroids");
		}
		String[] order = {"11", "12", "13", "17", "16", "15", "14", "8", "7", "6", "5", "4", "3", "2", "1", "10", "9"};
		if (ringOrder == null || !(ringOrder.containsAll(Arrays.asList(atomsToRemove)) && Arrays.asList(order).containsAll(ringOrder))) {
			throw new StructureBuildingException("des is only supported for steroids");
		}
		Set<Atom> atoms = new LinkedHashSet<>();
		for (String locant : atomsToRemove) {
			atoms.add(frag.getAtomByLocantOrThrow(locant));
		}
		Map<Atom, Atom> sharedAtomToRemovedNeighbour = new HashMap<>();
		for (String locant : sharedAtoms) {
			Atom sharedAtom = frag.getAtomByLocantOrThrow(locant);
			for (Atom neighbour : sharedAtom.getAtomNeighbours()) {
				if (atoms.contains(neighbour)) {
					sharedAtomToRemovedNeighbour.put(sharedAtom, neighbour);
				}
			}
		}
		for (Atom atom : atoms) {
			for (Atom neighbour : atom.getAtomNeighbours()) {
				if (!atoms.contains(neighbour) && !sharedAtomToRemovedNeighbour.containsKey(neighbour)) {
					throw new StructureBuildingException("des would remove a ring that has a side chain at position " + atom.getFirstLocant());
				}
			}
		}
		for (Atom atom : atoms) {
			removeAtom(atom);
		}
		for (Map.Entry<Atom, Atom> entry : sharedAtomToRemovedNeighbour.entrySet()) {
			replaceNeighbour(entry.getKey(), entry.getValue(), null);
		}
	}

	private void epi(String locant) throws StructureBuildingException {
		AtomParity parity = frag.getAtomByLocantOrThrow(locant).getAtomParity();
		if (parity == null) {
			throw new StructureBuildingException("epi requires the parent to have a defined configuration at position " + locant);
		}
		parity.setParity(-parity.getParity());
	}

	private static String[] splitPair(String locants) throws StructureBuildingException {
		String[] terms = locants.split(",");
		if (terms.length != 2) {
			throw new StructureBuildingException("Expected a pair of locants but found: " + locants);
		}
		return terms;
	}

	private Atom getCarbon(String locant) throws StructureBuildingException {
		Atom atom = frag.getAtomByLocantOrThrow(locant);
		if (atom.getElement() != ChemEl.C || atom.getCharge() != 0) {
			throw new StructureBuildingException("Only a carbon atom was expected at position: " + locant);
		}
		return atom;
	}

	private void removeAtom(Atom atom) {
		if (ringOrder != null) {
			ringOrder.removeAll(atom.getLocants());
		}
		fragManager.removeAtomAndAssociatedBonds(atom);
		atomsChanged = true;
	}

	private void insertInRingOrder(Atom newAtom, Atom a1, Atom a2) {
		if (ringOrder == null) {
			return;
		}
		if (areAdjacentInRingOrder(a1, a2)) {
			int index = Math.max(ringOrder.indexOf(a1.getFirstLocant()), ringOrder.indexOf(a2.getFirstLocant()));
			if (Math.abs(ringOrder.indexOf(a1.getFirstLocant()) - ringOrder.indexOf(a2.getFirstLocant())) != 1) {
				index++;//the first and last atoms
			}
			ringOrder.add(index, newAtom.getFirstLocant());
		}
		else if (isInteriorBond(a1, a2)) {
			newAtom.setProperty(Atom.IS_INTERIOR_RING_ATOM, true);
		}
	}

	private boolean isInteriorBond(Atom a1, Atom a2) {
		return (isInRingOrder(a1) || Boolean.TRUE.equals(a1.getProperty(Atom.IS_INTERIOR_RING_ATOM)))
				&& (isInRingOrder(a2) || Boolean.TRUE.equals(a2.getProperty(Atom.IS_INTERIOR_RING_ATOM)));
	}

	private boolean isInRingOrder(Atom atom) {
		return ringOrder != null && ringOrder.contains(atom.getFirstLocant());
	}

	private boolean areAdjacentInRingOrder(Atom a1, Atom a2) {
		if (!isInRingOrder(a1) || !isInRingOrder(a2)) {
			return false;
		}
		int difference = Math.abs(ringOrder.indexOf(a1.getFirstLocant()) - ringOrder.indexOf(a2.getFirstLocant()));
		return difference == 1 || difference == ringOrder.size() - 1;
	}

	/**
	 * @return The neighbour that is part of the ring system but isn't next to the atom on the perimeter e.g. C-5 for C-10 of a steroid
	 */
	private Atom findInteriorNeighbour(Atom atom) {
		for (Atom neighbour : atom.getAtomNeighbours()) {
			if (!areAdjacentInRingOrder(atom, neighbour) && isInteriorBond(atom, neighbour)) {
				return neighbour;
			}
		}
		return null;
	}

	/**
	 * Determines the parity of a ring atom from the direction of one of its ligands, using the same convention as StereochemistryHandler
	 * @param atom
	 * @param designatedAtom The ligand that is alpha or beta. May be an implicit hydrogen
	 * @param alphaOrBeta
	 * @return null if alpha/beta can't be interpreted for this atom
	 */
	private AtomParity determineParity(Atom atom, Atom designatedAtom, String alphaOrBeta) {
		if (!isInRingOrder(atom) || atom.hasSpareValency()) {
			return null;
		}
		int index = ringOrder.indexOf(atom.getFirstLocant());
		int size = ringOrder.size();
		Atom previous = frag.getAtomByLocant(ringOrder.get((index + size - 1) % size));
		Atom next = frag.getAtomByLocant(ringOrder.get((index + 1) % size));
		List<Atom> otherLigands = atom.getAtomNeighbours();
		if (previous == null || next == null || !otherLigands.remove(previous) || !otherLigands.remove(next)) {
			return null;
		}
		int hydrogenCount = StructureBuildingMethods.calculateSubstitutableHydrogenAtoms(atom);
		for (int i = 0; i < hydrogenCount; i++) {
			otherLigands.add(AtomParity.hydrogen);
		}
		if (otherLigands.size() != 2 || !otherLigands.remove(designatedAtom)) {
			return null;
		}
		Atom otherAtom = otherLigands.get(0);
		if (otherAtom == designatedAtom) {
			return null;
		}
		boolean otherIsInterior = otherAtom != AtomParity.hydrogen && isInteriorBond(atom, otherAtom);
		Atom[] atomRefs4 = otherIsInterior ? new Atom[]{previous, otherAtom, designatedAtom, next} : new Atom[]{previous, designatedAtom, otherAtom, next};
		int parity = alphaOrBeta.equals("alpha") ? 1 : -1;
		return new AtomParity(atomRefs4, parity);
	}

	private void setParityCheckingForContradiction(Atom atom, AtomParity newParity) throws StructureBuildingException {
		AtomParity currentParity = atom.getAtomParity();
		if (currentParity != null && atomsWithExplicitConfiguration.contains(atom) && !StereochemistryHandler.checkEquivalencyOfAtomsRefs4AndParity(currentParity.getAtomRefs4(), currentParity.getParity(), newParity.getAtomRefs4(), newParity.getParity())) {
			throw new StructureBuildingException("contradictory alpha/beta stereochemistry at position " + atom.getFirstLocant());
		}
		atom.setAtomParity(newParity.getAtomRefs4(), newParity.getParity());
		atomsWithExplicitConfiguration.add(atom);
	}

	/**
	 * Updates the stereochemistry of an atom after one of its ligands has been replaced
	 * @param atom
	 * @param oldNeighbour The former ligand, which can be the implicit hydrogen
	 * @param newNeighbour The ligand in the same position, or null for hydrogen
	 */
	private static void replaceNeighbour(Atom atom, Atom oldNeighbour, Atom newNeighbour) {
		AtomParity parity = atom.getAtomParity();
		if (parity != null) {
			Atom replacement = newNeighbour == null ? AtomParity.hydrogen : newNeighbour;
			List<Atom> refs = Arrays.asList(parity.getAtomRefs4().clone());
			int index = refs.indexOf(oldNeighbour);
			if (index != -1) {
				if (refs.contains(replacement)) {
					atom.setAtomParity(null);//two hydrogens
				}
				else {
					refs.set(index, replacement);
					atom.setAtomParity(refs.toArray(new Atom[4]), parity.getParity());
				}
			}
		}
		for (Bond bond : atom.getBonds()) {
			BondStereo bondStereo = bond.getBondStereo();
			if (bondStereo == null) {
				continue;
			}
			Atom[] refs = bondStereo.getAtomRefs4();
			for (int[] indices : new int[][]{{1, 0}, {2, 3}}) {
				if (refs[indices[0]] == atom && refs[indices[1]] == oldNeighbour) {
					if (newNeighbour == null) {
						bond.setBondStereo(null);
					}
					else {
						refs[indices[1]] = newNeighbour;
					}
				}
			}
		}
	}

	/**
	 * @return The atoms that can be reached from the given atom, without going through atomToAvoid
	 */
	private static Set<Atom> getConnectedAtoms(Atom start, Atom atomToAvoid) {
		Set<Atom> visited = new LinkedHashSet<>();
		visited.add(start);
		List<Atom> toVisit = new ArrayList<>(visited);
		for (int i = 0; i < toVisit.size(); i++) {
			for (Atom neighbour : toVisit.get(i).getAtomNeighbours()) {
				if (neighbour != atomToAvoid && visited.add(neighbour)) {
					toVisit.add(neighbour);
				}
			}
		}
		return visited;
	}
}
