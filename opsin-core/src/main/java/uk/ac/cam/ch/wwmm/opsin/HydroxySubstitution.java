package uk.ac.cam.ch.wwmm.opsin;

import static uk.ac.cam.ch.wwmm.opsin.XmlDeclarations.*;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.regex.Pattern;

/**
 * Chooses the atom that is substituted when the locant (or lack of one) of a prefix, taken literally, would lead to an
 * atom other than the hydroxy group that is meant:
 * O-acetylmalic acid is acetylated on its alcohol, rather than being an anhydride
 * 2,3-dibenzoyltartaric acid and dibenzoyltartaric acid are also esters of the alcohols, rather than being ketones
 * 2,3-O-dimethylglucose is methylated on both O2 and O3
 */
class HydroxySubstitution {

	private static final Pattern matchOxygenLocant = Pattern.compile("O'*");
	private static final Pattern matchPositionLocant = Pattern.compile("[1-9]\\d*[a-z]?'*");
	private static final Pattern matchPositionedOxygenLocant = Pattern.compile("O[1-9]\\d*[a-z]?'*");
	
	private HydroxySubstitution() {}

	/**
	 * In names such as 2,3-O-dimethylglucose the O applies to all of the locants. This is only assumed if they all have an oxygen.
	 * Doesn't cover N as 2,4-N-dimethylpyridin-4-amine may be the intention
	 * @param substituent
	 * @param locants
	 * @return
	 * @throws StructureBuildingException
	 */
	static String[] distributeOxygenLocant(Element substituent, String[] locants) throws StructureBuildingException {
		int last = locants.length - 1;
		if (last < 1 || !matchPositionedOxygenLocant.matcher(locants[last]).matches()) {
			return locants;
		}
		String[] oxygenLocants = locants.clone();
		for (int i = 0; i < last; i++) {
			if (!matchPositionLocant.matcher(locants[i]).matches()) {
				return locants;
			}
			oxygenLocants[i] = "O" + locants[i];
			if (StructureBuildingMethods.findSubstitutionTarget(substituent, oxygenLocants[i]) == null) {
				return locants;
			}
		}
		return oxygenLocants;
	}

	/**
	 * Returns the atom to use instead of the atom that literally has the given locant (typically this is the same atom)
	 * @param state
	 * @param substituent
	 * @param frag The fragment of the substituent. This must have a single outAtom
	 * @param locant
	 * @param target May be null
	 * @return
	 * @throws StructureBuildingException
	 */
	static Atom correctLocantedTarget(BuildState state, Element substituent, Fragment frag, String locant, Atom target) throws StructureBuildingException {
		if (frag.getOutAtom(0).getValency() != 1) {
			return target;
		}
		Atom from = frag.getOutAtom(0).getAtom();
		if (matchOxygenLocant.matcher(locant).matches()) {
			return correctOxygenTarget(state, substituent, from, locant, target);
		}
		if (locant.equals("P") && target == null) {//P-NITROANILINE
			return findFreeRingPosition(substituent, "para");
		}
		if (target != null && target.getElement() == ChemEl.C && matchPositionLocant.matcher(locant).matches() && isAcylLike(from)) {
			Fragment parentFrag = target.getFrag();
			List<Atom> alcohols = findAlcohols(parentFrag, false);
			if (isTriviallyNamedPolyol(parentFrag, alcohols.size())) {
				for (Atom alcohol : alcohols) {
					if (alcohol.getAtomNeighbours().contains(target) && isFree(alcohol)) {
						return alcohol;
					}
				}
			}
		}
		return target;
	}

	private static Atom correctOxygenTarget(BuildState state, Element substituent, Atom from, String locant, Atom target) throws StructureBuildingException {
		if (locant.equals("O") && (target == null || !isFree(target) || formsBondUnlikelyToBeIntended(from))) {
			Atom ortho = findFreeRingPosition(substituent, "ortho");
			if (ortho != null && (target == null || (target.getFrag() == ortho.getFrag() && (isFree(target) || findAllAlcohols(substituent, target.getFrag()).isEmpty())))) {
				return ortho;//O-NITROPHENOL
			}
		}
		if (target == null || !isCarbonylDerivedOxygen(target)) {
			return target;
		}
		Fragment parentFrag = target.getFrag();
		List<Atom> alcohols = findAllAlcohols(substituent, parentFrag);
		List<Atom> freeAlcohols = new ArrayList<>();
		for (Atom alcohol : alcohols) {
			if (isFree(alcohol)) {
				freeAlcohols.add(alcohol);
			}
		}
		if (locant.equals("O")) {
			if (!freeAlcohols.isEmpty()) {
				if (countSubstituentsOnUnpositionedOxygen(substituent) < freeAlcohols.size() && AmbiguityChecker.isSubstitutionAmbiguous(freeAlcohols, 1)) {
					state.addIsAmbiguous("Connection of " + from.getFrag().getTokenEl().getValue() + " to a hydroxy of " + parentFrag.getTokenEl().getValue());
				}
				return freeAlcohols.get(0);
			}
			if (alcohols.isEmpty() && isFree(target)) {
				if (parentFrag.getAtomByLocant("ortho") != null && !AMINOACID_TYPE_VAL.equals(parentFrag.getType())) {
					throw new StructureBuildingException("O- could either mean that the acid is esterified, or be a miscapitalised o-");
				}
				List<Atom> acidOxygens = new ArrayList<>();
				for (Atom atom : parentFrag) {
					if (atom.getElement() == ChemEl.O && isFree(atom) && isCarbonylDerivedOxygen(atom)) {
						acidOxygens.add(atom);
					}
				}
				if (acidOxygens.size() > 1 && AmbiguityChecker.isSubstitutionAmbiguous(acidOxygens, 1)) {
					state.addIsAmbiguous("Connection of " + from.getFrag().getTokenEl().getValue() + " to an acid of " + parentFrag.getTokenEl().getValue());
				}
			}
			return target;
		}
		//the alcohols are numbered before the acids i.e. O,O'-dimethylsalicylic acid involves both types of oxygen
		int index = StringTools.countTerminalPrimes(locant);
		if (index < alcohols.size()) {
			if (Math.max(index + 1, countSubstituentsOnUnpositionedOxygen(substituent)) < freeAlcohols.size() && AmbiguityChecker.isSubstitutionAmbiguous(freeAlcohols, 1)) {
				state.addIsAmbiguous("Connection of " + from.getFrag().getTokenEl().getValue() + " to a hydroxy of " + parentFrag.getTokenEl().getValue());
			}
			return alcohols.get(index);
		}
		if (alcohols.isEmpty()) {
			return target;
		}
		return parentFrag.getAtomByLocant("O" + locant.substring(1 + alcohols.size()));
	}

	/**
	 * For acyl, silyl, trityl and similar prefixes returns the hydroxy groups that they are expected to be connected to
	 * when no locant is given e.g. dibenzoyltartaric acid, triacetyluridine
	 * Returns null if this isn't expected to be the case
	 * @param substituent
	 * @param frag
	 * @param numberOfSubstitutions
	 * @return
	 * @throws StructureBuildingException
	 */
	static List<Atom> findHydroxysForUnlocantedSubstituent(Element substituent, Fragment frag, int numberOfSubstitutions) throws StructureBuildingException {
		OutAtom outAtom = frag.getOutAtom(0);
		if (outAtom.getValency() != 1 || !isAcylLike(outAtom.getAtom())) {
			return null;
		}
		List<Fragment> possibleParents = StructureBuildingMethods.findAlternativeFragments(substituent);
		if (possibleParents.isEmpty()) {
			return null;
		}
		Fragment parentFrag = possibleParents.get(0);
		if (parentFrag.getDefaultInAtom() != null && parentFrag.getDefaultInAtom().getElement() == ChemEl.O) {
			return null;//e.g. acetylsalicylic acid
		}
		for (Atom atom : parentFrag) {
			if (atom.getElement() == ChemEl.N && !atom.getAtomIsInACycle() && isFree(atom)) {
				return null;
			}
		}
		List<Atom> freeAlcohols = new ArrayList<>();
		for (Atom alcohol : findAlcohols(parentFrag, false)) {
			if (isFree(alcohol)) {
				freeAlcohols.add(alcohol);
			}
		}
		if (freeAlcohols.isEmpty()) {
			return null;
		}
		if ((hasCarboxyGroup(parentFrag) && freeAlcohols.size() >= numberOfSubstitutions) ||
				(CARBOHYDRATE_TYPE_VAL.equals(parentFrag.getType()) || BIOCHEMICAL_SUBTYPE_VAL.equals(parentFrag.getSubType())) && freeAlcohols.size() == numberOfSubstitutions) {
			return freeAlcohols;
		}
		return null;
	}

	/**
	 * Is there a choice of alcohols, such that a numeric locant is sensible even if it is an oxygen that is substituted?
	 * 2-acetyllactic acid is genuinely acylated on carbon
	 */
	private static boolean isTriviallyNamedPolyol(Fragment frag, int alcoholCount) {
		return (alcoholCount > 1 && hasCarboxyGroup(frag)) ||
				CARBOHYDRATE_TYPE_VAL.equals(frag.getType()) ||
				(BIOCHEMICAL_SUBTYPE_VAL.equals(frag.getSubType()) && alcoholCount > 0);
	}

	private static boolean hasCarboxyGroup(Fragment frag) {
		for (Atom atom : frag) {
			if (atom.getElement() == ChemEl.O && atom.getBondCount() > 0 && atom.getFirstBond().getOrder() == 1 && isCarbonylDerivedOxygen(atom)) {
				return true;
			}
		}
		return false;
	}

	/**
	 * Is this the attachment point of an acyl, sulfonyl, silyl or trityl group.
	 * i.e. of groups that in a trivially named alcohol are practically always on oxygen
	 */
	private static boolean isAcylLike(Atom from) {
		if (from.getElement() == ChemEl.Si) {
			return true;
		}
		int oxo = 0;
		int carbon = 0;
		int aryl = 0;
		for (Bond bond : from.getBonds()) {
			Atom neighbour = bond.getOtherAtom(from);
			if (neighbour.getElement() == ChemEl.O && bond.getOrder() == 2) {
				oxo++;
			}
			else if (neighbour.getElement() == ChemEl.C) {
				carbon++;
				if (neighbour.hasSpareValency()) {
					aryl++;
				}
			}
			else {
				return false;//carboxy, carbamoyl, sulfamoyl etc.
			}
		}
		if (from.getElement() == ChemEl.C) {
			return (oxo == 1 && carbon == 1) || aryl == 3;
		}
		return from.getElement() == ChemEl.S && oxo == 2 && carbon == 1;
	}

	private static boolean formsBondUnlikelyToBeIntended(Atom from) {
		ChemEl chemEl = from.getElement();
		return chemEl == ChemEl.O || chemEl == ChemEl.N || chemEl.isHalogen();
	}

	private static Atom findFreeRingPosition(Element substituent, String locant) throws StructureBuildingException {
		Atom atom = StructureBuildingMethods.findSubstitutionTarget(substituent, locant);
		return atom != null && atom.getElement() == ChemEl.C && isFree(atom) ? atom : null;
	}

	/** Free includes ionised i.e. salts and unformed esters */
	private static boolean isFree(Atom atom) {
		return StructureBuildingMethods.calculateSubstitutableHydrogenAtoms(atom) - (atom.hasSpareValency() ? 1 : 0) > 0;
	}

	/**
	 * Is this an oxygen of a carboxylic acid (or of something derived from one) or of an aldehyde/ketone.
	 * If there is another chalcogen O- distinguishes between them, and in carbamates and hydroxamic acids O- is also needed
	 */
	private static boolean isCarbonylDerivedOxygen(Atom atom) {
		if (atom.getElement() != ChemEl.O) {
			return false;
		}
		Atom carbonyl = null;
		for (Atom neighbour : atom.getAtomNeighbours()) {
			if (neighbour.getElement() != ChemEl.C) {
				return false;
			}
			if (carbonyl == null) {
				carbonyl = neighbour;
			}
		}
		if (carbonyl == null) {
			return false;
		}
		boolean hasOxo = false;
		int hetero = 0;
		for (Bond bond : carbonyl.getBonds()) {
			ChemEl chemEl = bond.getOtherAtom(carbonyl).getElement();
			if (chemEl == ChemEl.O && bond.getOrder() == 2) {
				hasOxo = true;
			}
			else if (chemEl.isChalcogen() && chemEl != ChemEl.O) {
				return false;
			}
			if (chemEl != ChemEl.C && chemEl != ChemEl.H) {
				hetero++;
			}
		}
		return hasOxo && hetero <= 2;
	}

	/** The alcohols of the fragment followed by the hydroxy prefixes that apply to it, or failing that those elsewhere in the name */
	private static List<Atom> findAllAlcohols(Element substituent, Fragment parentFrag) {
		List<Atom> alcohols = findAlcohols(parentFrag, true);
		List<Atom> bracketed = new ArrayList<>();
		for (Element group : OpsinTools.getDescendantElementsWithTagName(substituent.getParent(), GROUP_EL)) {
			Fragment frag = group.getFrag();
			if (frag == null || frag == parentFrag || isWithin(group, substituent)) {
				continue;
			}
			if (group.getValue().startsWith("hydrox") && frag.getAtomCount() == 1) {
				List<Atom> list = group.getParent().getParent() == substituent.getParent() ? alcohols : bracketed;
				Atom oxygen = frag.getFirstAtom();
				if (oxygen.getElement() == ChemEl.O && isAttachedToCarbonOrUnattached(oxygen)) {
					list.add(oxygen);
				}
			}
		}
		return alcohols.isEmpty() ? bracketed : alcohols;
	}

	private static boolean isWithin(Element el, Element ancestor) {
		for (Element parent = el; parent != null; parent = parent.getParent()) {
			if (parent == ancestor) {
				return true;
			}
		}
		return false;
	}

	private static boolean isAttachedToCarbonOrUnattached(Atom oxygen) {
		for (Atom neighbour : oxygen.getAtomNeighbours()) {
			if (neighbour.getElement() != ChemEl.C) {
				return false;
			}
		}
		return true;
	}

	/** Finds the hydroxy groups of a fragment, including those that have since been substituted */
	private static List<Atom> findAlcohols(Fragment frag, boolean includeSuffixes) {
		List<Atom> alcohols = new ArrayList<>();
		for (Atom atom : frag) {
			if (atom.getElement() != ChemEl.O || (!includeSuffixes && SUFFIX_TYPE_VAL.equals(atom.getType()))) {
				continue;
			}
			Atom carbon = null;
			int neighboursInFrag = 0;
			for (Bond bond : atom.getBonds()) {
				Atom neighbour = bond.getOtherAtom(atom);
				if (neighbour.getFrag() == frag) {
					neighboursInFrag++;
					if (neighbour.getElement() == ChemEl.C && bond.getOrder() == 1) {
						carbon = neighbour;
					}
				}
			}
			if (carbon != null && neighboursInFrag == 1 && atom.getOutValency() == 0 && !isDoublyBondedToHeteroatom(carbon)) {
				alcohols.add(atom);
			}
		}
		return alcohols;
	}

	private static boolean isDoublyBondedToHeteroatom(Atom carbon) {
		for (Bond bond : carbon.getBonds()) {
			if (bond.getOrder() == 2 && bond.getOtherAtom(carbon).getElement() != ChemEl.C) {
				return true;
			}
		}
		return false;
	}

	private static int countSubstituentsOnUnpositionedOxygen(Element substituent) {
		int count = 0;
		for (Element el : substituent.getParent().getChildElements()) {
			String locant = el == substituent ? "O" : el.getAttributeValue(LOCANT_ATR);
			if (locant != null) {
				for (String l : locant.split(",")) {
					if (matchOxygenLocant.matcher(l).matches()) {
						count++;
					}
				}
			}
		}
		return Math.max(count, 1);
	}
}
