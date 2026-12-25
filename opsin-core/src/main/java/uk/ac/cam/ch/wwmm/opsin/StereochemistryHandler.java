package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.Map.Entry;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

import uk.ac.cam.ch.wwmm.opsin.BondStereo.BondStereoValue;
import uk.ac.cam.ch.wwmm.opsin.OpsinWarning.OpsinWarningType;
import uk.ac.cam.ch.wwmm.opsin.StereoAnalyser.AxialBond;
import uk.ac.cam.ch.wwmm.opsin.StereoAnalyser.StereoBond;
import uk.ac.cam.ch.wwmm.opsin.StereoAnalyser.StereoCentre;
import static uk.ac.cam.ch.wwmm.opsin.XmlDeclarations.*;

/**
 * Identifies stereocentres, assigns stereochemistry elements to them and then uses the CIP rules to calculate appropriates atomParity/bondstereo tags
 * @author dl387
 *
 */
class StereochemistryHandler {
	
	private static final Logger LOG = LogManager.getLogger(StereochemistryHandler.class);

	private static final Pattern MATCH_NUMERIC_LOCANT = Pattern.compile("([1-9][0-9]*)('*)");
	private static final Pattern matchPseudoasymmetricDescriptor = Pattern.compile("[rs](\\^?\\*)?$");
	/** As the enantiomer of a compound has the same r/s descriptors, rs describes a mixture of diastereomers */
	private static final Pattern matchPseudoasymmetricMixture = Pattern.compile("r/?s$");
	
	private final BuildState state;
	private final Map<Atom, StereoCentre> atomStereoCentreMap;
	private final Map<Bond, StereoBond> bondStereoBondMap;
	private final Map<Atom, StereoCentre> notExplicitlyDefinedStereoCentreMap;
	private final Map<Bond, StereoBond> notExplicitlyDefinedStereoBondMap;
	private final Set<Set<Atom>> ringAtomPairsUsedForCisTrans = new HashSet<>();
	private final Map<Bond, AxialBond> bondAxialMap;
	private final Map<Bond, AxialBond> notExplicitlyDefinedAxialBondMap;
	private final List<Cumulene> cumulenes;
	private final List<Cumulene> notExplicitlyDefinedCumulenes;

	/** May be null, in which case only CIP rules 1 and 2 are used */
	private final StereoAnalyser stereoAnalyser;
	/** Non-null while assigning descriptors that may require CIP rules 3-5 */
	private StereoDescriptorResolver descriptorResolver;
	/** Non-null while assigning m/p, for which the groups at an end of the axis may only differ in configuration */
	private CipLabeller pseudoasymmetricAxisLabeller;
	/** Atoms/bonds which are possibly stereogenic, but were not identified by the StereoAnalyser as stereocentres/stereobonds */
	private final Set<Atom> configurationDependentAtoms = new HashSet<>();
	private final Set<Bond> configurationDependentBonds = new HashSet<>();
	private final Map<Atom, StereoGroupType> atomToUnresolvedStereoGroup = new HashMap<>();
	private final Set<StereoGroupType> stereoGroupsOfChiralCentres = new HashSet<>();

	/**
	 * @param stereoAnalyser The StereoAnalyser used to generate the other parameters. This allows CIP rules 3-5 to be used
	 */
	StereochemistryHandler(BuildState state,
						   Map<Atom, StereoCentre> atomStereoCentreMap,
						   Map<Bond, StereoBond> bondStereoBondMap,
						   Map<Bond, AxialBond> bondAxialMap,
						   List<Cumulene> cumulenes,
						   StereoAnalyser stereoAnalyser) {
		this.state = state;
		this.atomStereoCentreMap = atomStereoCentreMap;
		notExplicitlyDefinedStereoCentreMap = new HashMap<>(atomStereoCentreMap);
		this.bondStereoBondMap = bondStereoBondMap;
		notExplicitlyDefinedStereoBondMap = new HashMap<>(bondStereoBondMap);
		this.bondAxialMap = bondAxialMap;
		notExplicitlyDefinedAxialBondMap = new HashMap<>(bondAxialMap);
		this.cumulenes = cumulenes;
		notExplicitlyDefinedCumulenes = new ArrayList<>(cumulenes);
		this.stereoAnalyser = stereoAnalyser;
	}

	/**
	 * Processes and assigns stereochemistry elements to appropriate fragments
	 * Most names only require CIP rules 1 and 2, so the remaining rules are only considered if these are inadequate
	 * @param stereoChemistryEls 
	 * @throws StructureBuildingException
	 */
	void applyStereochemicalElements(List<Element> stereoChemistryEls) throws StructureBuildingException {
		boolean warnOnFailure = state.n2sConfig.warnRatherThanFailOnUninterpretableStereochemistry();
		if (stereoAnalyser == null || !containsDescriptorDependentOnCipRules(stereoChemistryEls)) {
			applyStereochemicalElements(stereoChemistryEls, warnOnFailure);
			return;
		}
		StereochemistrySnapshot initialState = new StereochemistrySnapshot(stereoChemistryEls);
		StereochemistryException failure;
		try {
			applyStereochemicalElements(stereoChemistryEls, false);
			return;
		}
		catch (StereochemistryException e) {
			failure = e;
		}
		initialState.restore();
		stereoAnalyser.findPossiblyStereogenicUnits(configurationDependentAtoms, configurationDependentBonds);
		configurationDependentAtoms.removeAll(atomStereoCentreMap.keySet());
		configurationDependentBonds.removeAll(bondStereoBondMap.keySet());
		descriptorResolver = new StereoDescriptorResolver(stereoAnalyser);
		try {
			applyStereochemicalElements(stereoChemistryEls, false);
			return;
		}
		catch (UnresolvableDescriptorsException e) {
			failure = e;
		}
		catch (StereochemistryException e) {
			//the initial failure is more informative
			LOG.debug(e.getMessage(), e);
		}
		finally {
			descriptorResolver = null;
		}
		if (!warnOnFailure) {
			throw failure;
		}
		initialState.restore();
		applyStereochemicalElements(stereoChemistryEls, true);
	}

	private boolean containsDescriptorDependentOnCipRules(List<Element> stereoChemistryEls) {
		for (Element stereoChemistryEl : stereoChemistryEls) {
			String type = stereoChemistryEl.getAttributeValue(TYPE_ATR);
			if (R_OR_S_TYPE_VAL.equals(type) || E_OR_Z_TYPE_VAL.equals(type)) {
				return true;
			}
		}
		return false;
	}

	/** Thrown if stereodescriptors were successfully matched to atoms/bonds, but no configuration could be found that corresponds to them */
	private static class UnresolvableDescriptorsException extends StereochemistryException {
		private static final long serialVersionUID = 1L;
		UnresolvableDescriptorsException(StereochemistryException cause) {
			super(cause.getMessage(), cause);
		}
	}

	/** Allows the changes made by applyStereochemicalElements to be undone */
	private class StereochemistrySnapshot {
		private final Map<Atom, AtomParity> atomParities = new HashMap<>();
		private final Map<AtomParity, Integer> parities = new IdentityHashMap<>();
		private final Map<AtomParity, StereoGroup> stereoGroups = new IdentityHashMap<>();
		private final Map<Bond, BondStereo> bondStereos = new HashMap<>();
		private final List<Element> stereoChemistryEls;
		private final List<Element> parents = new ArrayList<>();
		private final List<Element> nextSiblings = new ArrayList<>();
		private final int warningCount = state.getWarnings().size();
		private final int numRacGrps = state.numRacGrps;

		StereochemistrySnapshot(List<Element> stereoChemistryEls) {
			for (Atom atom : stereoAnalyser.getAtoms()) {
				AtomParity atomParity = atom.getAtomParity();
				if (atomParity != null) {
					atomParities.put(atom, atomParity);
					parities.put(atomParity, atomParity.getParity());
					stereoGroups.put(atomParity, atomParity.getStereoGroup());
				}
			}
			for (Bond bond : stereoAnalyser.getBonds()) {
				if (bond.getBondStereo() != null) {
					bondStereos.put(bond, bond.getBondStereo());
				}
			}
			this.stereoChemistryEls = stereoChemistryEls;
			for (Element stereoChemistryEl : stereoChemistryEls) {
				parents.add(stereoChemistryEl.getParent());
				nextSiblings.add(OpsinTools.getNextSibling(stereoChemistryEl));
			}
		}

		void restore() {
			for (Atom atom : stereoAnalyser.getAtoms()) {
				AtomParity atomParity = atomParities.get(atom);
				if (atomParity != null) {
					atomParity.setParity(parities.get(atomParity));
					atomParity.setStereoGroup(stereoGroups.get(atomParity));
				}
				atom.setAtomParity(atomParity);
			}
			for (Bond bond : stereoAnalyser.getBonds()) {
				bond.setBondStereo(bondStereos.get(bond));
			}
			//elements with the same parent are in left to right order, so going backwards means that the next sibling will have already been restored
			for (int i = stereoChemistryEls.size() - 1; i >= 0; i--) {
				Element stereoChemistryEl = stereoChemistryEls.get(i);
				if (stereoChemistryEl.getParent() == null) {
					Element nextSibling = nextSiblings.get(i);
					if (nextSibling != null) {
						OpsinTools.insertBefore(nextSibling, stereoChemistryEl);
					}
					else {
						parents.get(i).addChild(stereoChemistryEl);
					}
				}
			}
			List<OpsinWarning> warnings = state.getWarnings();
			warnings.subList(warningCount, warnings.size()).clear();
			state.numRacGrps = numRacGrps;
			notExplicitlyDefinedStereoCentreMap.clear();
			notExplicitlyDefinedStereoCentreMap.putAll(atomStereoCentreMap);
			notExplicitlyDefinedStereoBondMap.clear();
			notExplicitlyDefinedStereoBondMap.putAll(bondStereoBondMap);
			notExplicitlyDefinedAxialBondMap.clear();
			notExplicitlyDefinedAxialBondMap.putAll(bondAxialMap);
			notExplicitlyDefinedCumulenes.clear();
			notExplicitlyDefinedCumulenes.addAll(cumulenes);
			ringAtomPairsUsedForCisTrans.clear();
		}
	}

	private void applyStereochemicalElements(List<Element> stereoChemistryEls, boolean warnOnFailure) throws StructureBuildingException {
		List<Element> locantedStereoChemistryEls = new ArrayList<>();
		List<Element> unlocantedStereoChemistryEls = new ArrayList<>();
		List<Element> carbohydrateStereoChemistryEls = new ArrayList<>();
		List<Element> globalRacemicOrRelative = new ArrayList<>();
		List<Element> mesoEls = new ArrayList<>();
		for (Element stereoChemistryElement : stereoChemistryEls) {
			if (stereoChemistryElement.getAttributeValue(LOCANT_ATR)!=null){
				locantedStereoChemistryEls.add(stereoChemistryElement);
			}
			else if (stereoChemistryElement.getAttributeValue(TYPE_ATR).equals(CARBOHYDRATECONFIGURATIONPREFIX_TYPE_VAL)){
				carbohydrateStereoChemistryEls.add(stereoChemistryElement);
			}
			else if (stereoChemistryElement.getAttributeValue(TYPE_ATR).equals(RAC_TYPE_VAL) ||
							 stereoChemistryElement.getAttributeValue(TYPE_ATR).equals(REL_TYPE_VAL)) {
				globalRacemicOrRelative.add(stereoChemistryElement);
			}
			else if (stereoChemistryElement.getAttributeValue(TYPE_ATR).equals(MESO_TYPE_VAL)) {
				mesoEls.add(stereoChemistryElement);
			} else{
				unlocantedStereoChemistryEls.add(stereoChemistryElement);
			}
		}
		//m/p refer to an axis with groups that only differ in configuration, hence these groups must be assigned first
		Collections.sort(locantedStereoChemistryEls, Comparator.comparing(StereochemistryHandler::isPseudoasymmetricAxis));
		List<Element> pseudoasymmetricAxisEls = new ArrayList<>();
		if (descriptorResolver != null) {
			for (Element stereoChemistryEl : locantedStereoChemistryEls) {
				if (isPseudoasymmetricAxis(stereoChemistryEl)) {
					pseudoasymmetricAxisEls.add(stereoChemistryEl);
				}
			}
			locantedStereoChemistryEls.removeAll(pseudoasymmetricAxisEls);
		}
		//perform locanted before unlocanted to avoid unlocanted elements using the stereocentres a locanted element refers to
		for (Element stereochemistryEl : locantedStereoChemistryEls) {
			try {
				matchStereochemistryToAtomsAndBonds(stereochemistryEl);
			}
			catch (StereochemistryException e) {
				if (warnOnFailure){
					state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED, e.getMessage());
				}
				else{
					throw e;
				}
			}
		}
		if (!carbohydrateStereoChemistryEls.isEmpty()){
			processCarbohydrateStereochemistry(carbohydrateStereoChemistryEls);
		}
		if (descriptorResolver != null) {
			//cis/trans can only be checked against the locanted descriptors once these have been resolved
			moveCisTransToEnd(unlocantedStereoChemistryEls);
		}
		boolean descriptorsResolved = descriptorResolver == null;
		for (Element stereochemistryEl : unlocantedStereoChemistryEls) {
			if (!descriptorsResolved && stereochemistryEl.getAttributeValue(TYPE_ATR).equals(CISORTRANS_TYPE_VAL)) {
				resolveDescriptors();
				descriptorsResolved = true;
			}
			try {
				matchStereochemistryToAtomsAndBonds(stereochemistryEl);
			}
			catch (StereochemistryException e) {
				if (warnOnFailure){
					state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED, e.getMessage());
				}
				else{
					throw e;
				}
			}
		}

		if (!descriptorsResolved) {
			resolveDescriptors();
		}

		if (!pseudoasymmetricAxisEls.isEmpty()) {
			pseudoasymmetricAxisLabeller = new CipLabeller(stereoAnalyser.getAtoms(), stereoAnalyser.getBonds());
			try {
				for (Element stereochemistryEl : pseudoasymmetricAxisEls) {
					matchStereochemistryToAtomsAndBonds(stereochemistryEl);
				}
			}
			finally {
				pseudoasymmetricAxisLabeller = null;
			}
		}

		for (Element mesoEl : mesoEls) {//requires the configuration of any other stereocentres to be known
			try {
				matchStereochemistryToAtomsAndBonds(mesoEl);
			}
			catch (StereochemistryException e) {
				if (warnOnFailure){
					state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED, e.getMessage());
				}
				else{
					throw e;
				}
			}
		}

		if (globalRacemicOrRelative.size() > 1) {
			if (warnOnFailure){
				state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED, "More than one global indicator of rac- or rel- was specified");
			} else {
				throw new StructureBuildingException("More than one global indicator of rac- or rel- was specified");
			}
		}

		for (Element stereochemistryEl : globalRacemicOrRelative) {
			try {
				matchStereochemistryToAtomsAndBonds(stereochemistryEl);
			}
			catch (StereochemistryException e) {
				if (warnOnFailure){
					state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED, e.getMessage());
				}
				else{
					throw e;
				}
			}
		}
	}

	private static boolean isPseudoasymmetricAxis(Element stereoChemistryEl) {
		String value = stereoChemistryEl.getAttributeValue(VALUE_ATR);
		return AXIAL_TYPE_VAL.equals(stereoChemistryEl.getAttributeValue(TYPE_ATR)) && ("m".equals(value) || "p".equals(value));
	}

	private void moveCisTransToEnd(List<Element> stereoChemistryEls) {
		List<Element> cisTransEls = new ArrayList<>();
		for (Element stereoChemistryEl : stereoChemistryEls) {
			if (stereoChemistryEl.getAttributeValue(TYPE_ATR).equals(CISORTRANS_TYPE_VAL)) {
				cisTransEls.add(stereoChemistryEl);
			}
		}
		stereoChemistryEls.removeAll(cisTransEls);
		stereoChemistryEls.addAll(cisTransEls);
	}

	/**
	 * Assigns configurations to the atoms and bonds where CIP rules 1 and 2 were insufficient
	 */
	private void resolveDescriptors() throws StereochemistryException {
		if (stereoGroupsOfChiralCentres.size() > 1) {
			throw new StereochemistryException("Mixtures of absolute, relative and racemic descriptors are only supported if CIP rules 1 and 2 are sufficient");
		}
		try {
			descriptorResolver.resolve();
		}
		catch (StereochemistryException e) {
			throw new UnresolvableDescriptorsException(e);
		}
		for (Entry<Atom, StereoGroupType> entry : atomToUnresolvedStereoGroup.entrySet()) {
			//the configuration of a pseudoasymmetric centre is inverted, although its descriptor is not, in the enantiomer
			StereoGroupType stereoGroupType = stereoGroupsOfChiralCentres.isEmpty() ? entry.getValue() : stereoGroupsOfChiralCentres.iterator().next();
			entry.getKey().setStereoGroup(new StereoGroup(stereoGroupType));
		}
	}

	/**
	 * Checks that all atomParity and bondStereo elements correspond to identified stereocentres.
	 * If they do not, they have assumedly been removed by substitution and hence the atomPaity/bondStereo is removed
	 * @param bondsWithPreDefinedBondStereo 
	 * @param atomsWithPreDefinedAtomParity 
	 */
	void removeRedundantStereoCentres(List<Atom> atomsWithPreDefinedAtomParity, List<Bond> bondsWithPreDefinedBondStereo) {
		for (Atom atom : atomsWithPreDefinedAtomParity) {
			if (!atomStereoCentreMap.containsKey(atom) && !atomToUnresolvedStereoGroup.containsKey(atom)){
				atom.setAtomParity(null);
			}
		}
		for (Bond bond : bondsWithPreDefinedBondStereo) {
			if (!bondStereoBondMap.containsKey(bond)){
				bond.setBondStereo(null);
			}
		}
	}

	/**
	 * Attempts to locate a suitable atom/bond for the stereochemistryEl, applies it and detaches the stereochemsitry
	 * @param stereoChemistryEl
	 * @throws StructureBuildingException
	 * @throws StereochemistryException 
	 */
	private void matchStereochemistryToAtomsAndBonds(Element stereoChemistryEl) throws StructureBuildingException, StereochemistryException {
		String stereoChemistryType =stereoChemistryEl.getAttributeValue(TYPE_ATR);
		if (stereoChemistryType.equals(R_OR_S_TYPE_VAL)){
			assignStereoCentre(stereoChemistryEl);
		}
		else if (stereoChemistryType.equals(E_OR_Z_TYPE_VAL)){
			assignStereoBond(stereoChemistryEl);
		}
		else if (stereoChemistryType.equals(CISORTRANS_TYPE_VAL)){
			if (!assignCisTransOnRing(stereoChemistryEl, false)){
				try {
					assignStereoBond(stereoChemistryEl);
				}
				catch (StereochemistryException e) {
					if (!assignCisTransOnRing(stereoChemistryEl, true)) {
						throw e;
					}
				}
			}
		}
		else if (stereoChemistryType.equals(ALPHA_OR_BETA_TYPE_VAL)){
			assignAlphaBetaXiStereochem(stereoChemistryEl);
		}
		else if (stereoChemistryType.equals(DLSTEREOCHEMISTRY_TYPE_VAL)){
			assignDlStereochem(stereoChemistryEl);
		}
		else if (stereoChemistryType.equals(RAC_TYPE_VAL)){
			applyGlobalRacOrRelFlags(stereoChemistryEl, StereoGroupType.Rac);
		}
		else if (stereoChemistryType.equals(REL_TYPE_VAL)){
			applyGlobalRacOrRelFlags(stereoChemistryEl, StereoGroupType.Rel);
		}
		else if (stereoChemistryType.equals(MESO_TYPE_VAL)){
			assignMesoStereochem(stereoChemistryEl);
		}
		else if (stereoChemistryType.equals(ENDO_EXO_SYN_ANTI_TYPE_VAL)){
			throw new StereochemistryException(stereoChemistryType + " stereochemistry is not currently interpretable by OPSIN");
		}
		else if (stereoChemistryType.equals(RELATIVECISTRANS_TYPE_VAL)){
			throw new StereochemistryException(stereoChemistryType + " stereochemistry is not currently interpretable by OPSIN");
		}
		else if (stereoChemistryType.equals(AXIAL_TYPE_VAL)){
			if (!assignAxialStereochem(stereoChemistryEl)) {
				String message = "Could not find bond that: " + stereoChemistryEl.toXML() + " appeared to be referring to";
				if (stereoChemistryEl.getAttributeValue(LOCANT_ATR) != null) {
					message += ". Only the chirality axes of cumulenes and biaryls are supported (not chirality planes or helicity)";
				}
				throw new StereochemistryException(message);
			}
		}
		else if (stereoChemistryType.equals(OPTICALROTATION_TYPE_VAL)){
			state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED, "Optical rotation cannot be algorithmically used to assign stereochemistry. This term was ignored: " + stereoChemistryEl.getValue());
		}
		else{
			throw new StructureBuildingException("Unexpected stereochemistry type: " +stereoChemistryType);
		}
		stereoChemistryEl.detach();
	}

	/**
	 * Groups carbohydrateStereoChemistryEls by their parent element and
	 * sends them for further processing
	 * @param carbohydrateStereoChemistryEls
	 * @throws StructureBuildingException 
	 */
	private void processCarbohydrateStereochemistry(List<Element> carbohydrateStereoChemistryEls) throws StructureBuildingException {
		Map<Element, List<Element>> groupToStereochemEls = new HashMap<>();
		for (Element carbohydrateStereoChemistryEl : carbohydrateStereoChemistryEls) {
			Element nextGroup = OpsinTools.getNextSibling(carbohydrateStereoChemistryEl, GROUP_EL);
			if (nextGroup ==null || (!SYSTEMATICCARBOHYDRATESTEMALDOSE_SUBTYPE_VAL.equals(nextGroup.getAttributeValue(SUBTYPE_ATR)) &&
					!SYSTEMATICCARBOHYDRATESTEMKETOSE_SUBTYPE_VAL.equals(nextGroup.getAttributeValue(SUBTYPE_ATR)))){
				assignConfigurationalPrefixToPolyhydroxyalkyl(carbohydrateStereoChemistryEl);
				continue;
			}
			if (groupToStereochemEls.get(nextGroup)==null){
				groupToStereochemEls.put(nextGroup, new ArrayList<>());
			}
			groupToStereochemEls.get(nextGroup).add(carbohydrateStereoChemistryEl);
		}
		for (Entry<Element, List<Element>> entry : groupToStereochemEls.entrySet()) {
			assignCarbohydratePrefixStereochem(entry.getKey(), entry.getValue());
		}
	}

	/**
	 * Checks that the stereocentres are consistent with the compound being meso i.e. each is related by reflection to a constitutionally
	 * equivalent stereocentre of opposite configuration, or is on the mirror plane
	 * If there is just one pair of stereocentres their configuration need not be otherwise specified e.g. meso-butane-2,3-diol
	 * @param stereoChemistryEl
	 * @throws StructureBuildingException
	 * @throws StereochemistryException
	 */
	private void assignMesoStereochem(Element stereoChemistryEl) throws StructureBuildingException, StereochemistryException {
		Element word = stereoChemistryEl.getParent();
		while (!word.getName().equals(WORD_EL) && word.getParent() != null) {
			word = word.getParent();
		}
		Map<Integer, List<Atom>> environmentToStereoCentres = new HashMap<>();
		for (Element group : OpsinTools.getDescendantElementsWithTagName(word, GROUP_EL)) {
			for (Atom atom : group.getFrag()) {
				if (atomStereoCentreMap.containsKey(atom)) {
					Integer environment = stereoAnalyser.getAtomEnvironmentNumber(atom);
					if (environmentToStereoCentres.get(environment) == null) {
						environmentToStereoCentres.put(environment, new ArrayList<>());
					}
					environmentToStereoCentres.get(environment).add(atom);
				}
			}
		}
		String errorMessage = stereoChemistryEl.getValue() + " was used on a compound that is not meso, or for which this is insufficient to determine the configuration";
		boolean pairFound = false;
		for (List<Atom> stereoCentres : environmentToStereoCentres.values()) {
			if (stereoCentres.size() == 1 && hasConstitutionallyEquivalentNeighbours(stereoCentres.get(0))) {
				continue;//on mirror plane
			}
			if (stereoCentres.size() != 2) {
				throw new StereochemistryException(errorMessage);
			}
			pairFound = true;
			Atom atom1 = stereoCentres.get(0);
			Atom atom2 = stereoCentres.get(1);
			AtomParity parity1 = atom1.getAtomParity();
			AtomParity parity2 = atom2.getAtomParity();
			if (parity1 == null && parity2 == null && environmentToStereoCentres.size() == 1) {
				applyStereoChemistryToStereoCentre(atom1, atomStereoCentreMap.get(atom1), "R");
				applyStereoChemistryToStereoCentre(atom2, atomStereoCentreMap.get(atom2), "S");
				notExplicitlyDefinedStereoCentreMap.remove(atom1);
				notExplicitlyDefinedStereoCentreMap.remove(atom2);
			}
			else if (parity1 == null || parity2 == null || hasRConfiguration(atom1) == hasRConfiguration(atom2)) {
				throw new StereochemistryException(errorMessage);
			}
		}
		if (!pairFound) {
			throw new StereochemistryException(errorMessage);
		}
	}

	private boolean hasConstitutionallyEquivalentNeighbours(Atom atom) {
		Set<Integer> environments = new HashSet<>();
		for (Atom neighbour : atom.getAtomNeighbours()) {
			if (!environments.add(stereoAnalyser.getAtomEnvironmentNumber(neighbour))) {
				return true;
			}
		}
		return false;
	}

	private boolean hasRConfiguration(Atom atom) throws StructureBuildingException, StereochemistryException {
		AtomParity atomParity = atom.getAtomParity();
		applyStereoChemistryToStereoCentre(atom, atomStereoCentreMap.get(atom), "R");
		AtomParity rParity = atom.getAtomParity();
		atom.setAtomParity(atomParity);
		return checkEquivalencyOfAtomsRefs4AndParity(rParity.getAtomRefs4(), rParity.getParity(), atomParity.getAtomRefs4(), atomParity.getParity());
	}

	/**
	 * Applies global racemic/relative stereochemistry. The logic is follows:
	 * - Atoms are divided into two sets defined/undefined.
	 * - (1) If the name includes stereodescriptors for any of the defined atoms, all defined atoms are set to racemic/relative
	 *       e.g. rac-1-[(1R,2R)-1,2-dibromo-4-chlorocyclopentyl]piperidine. Any undefined atoms are left undefined
	 * - (2) If there is a single undefined stereogenic atom it is set to R and marked as racemic/relative
	 * - (3) If there is more than one the global specification is ignored.
	 * - (4) If there are no undefined stereocenters then they are set to racemic/relative
	 *
	 * @param stereoChemistryEl the stereo chemistry element
	 * @param groupType the stereo group Rac(emic) or Rel(ative).
	 * @throws StructureBuildingException
	 * @throws StereochemistryException
	 */
	private void applyGlobalRacOrRelFlags(Element stereoChemistryEl, StereoGroupType groupType) throws StructureBuildingException, StereochemistryException {

		Element wordParent = stereoChemistryEl.getParent();
		while (wordParent != null &&
				!wordParent.getName().equals(WORD_EL)) {
			wordParent = wordParent.getParent();
		}
		if (wordParent == null) {
			return;
		}

		Element parentSubBracketOrRoot = stereoChemistryEl.getParent();
		List<Fragment> possibleFragments = new ArrayList<>(StructureBuildingMethods.findAlternativeFragments(parentSubBracketOrRoot));
		List<Element> adjacentGroupEls = OpsinTools.getDescendantElementsWithTagName(parentSubBracketOrRoot, GROUP_EL);
		for (int i = adjacentGroupEls.size()-1; i >=0; i--) {
			possibleFragments.add(adjacentGroupEls.get(i).getFrag());
		}

		// collect all fragments that occur after
		List<Element> words = OpsinTools.getNextSiblingsOfType(wordParent, WORD_EL);
		for (Element word : words) {
			List<Element> possibleGroups = OpsinTools.getDescendantElementsWithTagName(word, GROUP_EL);
			for (int i = possibleGroups.size() - 1; i >= 0; i--) {
				possibleFragments.add(possibleGroups.get(i).getFrag());
			}
		}

		// first for all-ready (un)/defined stereochemistry
		List<Atom> undefinedStereo = new ArrayList<>();
		List<Atom> definedStereo   = new ArrayList<>();
		boolean stereoStatedByDescriptors = false;
		for (Fragment fragment : possibleFragments) {
			List<Atom> atomList = fragment.getAtomList();
			for (Atom potentialStereoAtom : atomList) {
				if (potentialStereoAtom.getAtomParity() != null) {
					definedStereo.add(potentialStereoAtom);
					if (atomToUnresolvedStereoGroup.containsKey(potentialStereoAtom) ||
							(atomStereoCentreMap.containsKey(potentialStereoAtom) && !notExplicitlyDefinedStereoCentreMap.containsKey(potentialStereoAtom))) {
						stereoStatedByDescriptors = true;
					}
				}
				else if (notExplicitlyDefinedStereoCentreMap.get(potentialStereoAtom) != null) {
					undefinedStereo.add(potentialStereoAtom);
				}
			}
		}

		if (!bondAxialMap.isEmpty()) {
			boolean axialStereoIgnored = false;
			for (Fragment fragment : possibleFragments) {
				for (Atom atom : fragment.getAtomList()) {
					for (Bond bond : atom.getBonds()) {
						if (bond.hasAtropisomerSpecified()) {
							// Global rac-/rel- is processed after assignment. Remove the absolute
							// configuration so warning mode cannot export it as a pure enantiomer.
							bond.setBondStereo(null);
							axialStereoIgnored = true;
						}
					}
				}
			}
			if (axialStereoIgnored) {
				throw new StereochemistryException("Racemic or relative axial stereochemistry is not currently supported");
			}
		}

		if (undefinedStereo.size() > 0 && !stereoStatedByDescriptors) {

			if (undefinedStereo.size() > 1) {
				state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED,
						"More than one undefined stereocenter for rac- or rel- mixture");
				return;
			}

			try {
				applyStereoChemistryToStereoCentre(undefinedStereo.get(0),
						notExplicitlyDefinedStereoCentreMap.get(undefinedStereo.get(0)),
						"R");
			} catch (CipOrderingException e) {
				state.addWarning(OpsinWarningType.STEREOCHEMISTRY_IGNORED,
						         "Could not set rac- or rel- stereochemistry: " + e.getMessage());
				return;
			}
			undefinedStereo.get(0).setStereoGroup(new StereoGroup(groupType));
			notExplicitlyDefinedStereoCentreMap.remove(undefinedStereo.get(0));
		} else {
			for (Atom atom : definedStereo) {
				atom.setStereoGroup(new StereoGroup(groupType));
			}
		}
	}

	/**
	 * Handles R/S stereochemistry.
	 * If CIP rules 1 and 2 are sufficient r/s is treated as R/S, as the names may just have had their case changed
	 * @param stereoChemistryEl
	 * @throws StructureBuildingException
	 * @throws StereochemistryException 
	 */
	private void assignStereoCentre(Element stereoChemistryEl) throws StructureBuildingException, StereochemistryException {
		//generally the LAST group in this list will be the appropriate group e.g. (5S)-5-ethyl-6-methylheptane where the heptane is the appropriate group
		//we use the same algorithm as for unlocanted substitution so as to deprecate assignment into brackets
		Element parentSubBracketOrRoot = stereoChemistryEl.getParent();
		List<Fragment> possibleFragments = StructureBuildingMethods.findAlternativeFragments(parentSubBracketOrRoot);
		List<Element> adjacentGroupEls = OpsinTools.getDescendantElementsWithTagName(parentSubBracketOrRoot, GROUP_EL);
		for (int i = adjacentGroupEls.size()-1; i >=0; i--) {
			possibleFragments.add(adjacentGroupEls.get(i).getFrag());
		}
		String locant = stereoChemistryEl.getAttributeValue(LOCANT_ATR);
		String rOrS = stereoChemistryEl.getAttributeValue(VALUE_ATR);
		String grpStr = stereoChemistryEl.getAttributeValue(STEREOGROUP_ATR);
		StereoGroupType grpType = grpStr != null ? StereoGroupType.valueOf(grpStr) : StereoGroupType.Unk;
		if (descriptorResolver != null) {
			String descriptorText = stereoChemistryEl.getValue();
			if (matchPseudoasymmetricMixture.matcher(descriptorText).find()) {
				throw new StereochemistryException(descriptorText + " stereochemistry is not currently interpretable by OPSIN");
			}
			if (matchPseudoasymmetricDescriptor.matcher(descriptorText).find()) {
				rOrS = rOrS.toLowerCase(Locale.ROOT);
			}
			else {
				stereoGroupsOfChiralCentres.add(grpType);
			}
		}
		for (Fragment fragment : possibleFragments) {
			if (attemptAssignmentOfStereoCentreToFragment(fragment, rOrS, locant, grpType)) {
				return;
			}
			if (locant == null && containsSecondaryPhosphaneStereocentre(fragment)) {
				//the descriptor would otherwise be given to a stereocentre within one of the substituents of the phosphane
				throw new StereochemistryException(stereoChemistryEl.getValue() + " appears to refer to a secondary phosphane/arsane, which are not supported as stereocentres");
			}
		}
		Element possibleWordParent = parentSubBracketOrRoot.getParent();
		if (possibleWordParent.getName().equals(WORD_EL) && possibleWordParent.getChild(0).equals(parentSubBracketOrRoot)){
			//something like (3R,4R,5R)-ethyl 4-acetamido-5-amino-3-(pentan-3-yloxy)cyclohex-1-enecarboxylate
			//i.e. the stereochemistry is in a different word to what it is applied to
			List<Element> words = OpsinTools.getNextSiblingsOfType(possibleWordParent, WORD_EL);
			for (Element word : words) {
				List<Element> possibleGroups = OpsinTools.getDescendantElementsWithTagName(word, GROUP_EL);
				for (int i = possibleGroups.size()-1; i >=0; i--) {
					if (attemptAssignmentOfStereoCentreToFragment(possibleGroups.get(i).getFrag(), rOrS, locant, grpType)) {
						return;
					}
				}
			}
		}

		if (locant != null && assignBridgeheadNitrogen(possibleFragments, rOrS, locant, grpType)) {
			return;
		}

		if (locant == null && descriptorResolver != null) {
			for (Fragment fragment : possibleFragments) {
				for (Atom atom : fragment.getAtomList()) {
					if (configurationDependentAtoms.remove(atom)) {
						deferStereoCentreDescriptor(atom, rOrS, grpType);
						return;
					}
				}
			}
		}

		if (assignAxialStereochem(stereoChemistryEl)) {
			return;
		}

		throw new StereochemistryException("Could not find atom that: " + stereoChemistryEl.toXML() + " appeared to be referring to");
	}


	/**
	 * Does the fragment contain a P/As with a hydrogen and two different substituents
	 * @param fragment
	 * @return
	 */
	private boolean containsSecondaryPhosphaneStereocentre(Fragment fragment) {
		if (stereoAnalyser == null) {
			return false;
		}
		for (Atom atom : fragment) {
			if ((atom.getElement() == ChemEl.P || atom.getElement() == ChemEl.As) && atom.getBondCount() == 3 && atom.getIncomingValency() == 3) {
				int hydrogens = 0;
				Set<Integer> environments = new HashSet<>();
				for (Atom neighbour : atom.getAtomNeighbours()) {
					environments.add(stereoAnalyser.getAtomEnvironmentNumber(neighbour));
					if (neighbour.getElement() == ChemEl.H) {
						hydrogens++;
					}
				}
				if (hydrogens == 1 && environments.size() == 3) {
					return true;
				}
			}
		}
		return false;
	}

	/**
	 * Nitrogens at the bridgeheads of ring systems are only treated as stereocentres if a descriptor is given for them.
	 * Often their configuration is implied by that of the other bridgehead e.g. (1S,2S,4S,5R)-5-ethenyl-1-azabicyclo[2.2.2]octane-2-carbaldehyde
	 * @param possibleFragments
	 * @param rOrS
	 * @param locant
	 * @param stereoType
	 * @return true if the locant refers to such a nitrogen, and its configuration was set
	 */
	private boolean assignBridgeheadNitrogen(List<Fragment> possibleFragments, String rOrS, String locant, StereoGroupType stereoType) throws StereochemistryException, StructureBuildingException {
		for (Fragment fragment : possibleFragments) {
			Atom atom = fragment.getAtomByLocant(locant);
			if (atom != null) {
				if (atom.getAtomParity() != null || !StereoAnalyser.isBridgeheadNitrogen(atom)) {
					return false;
				}
				applyStereoChemistryToStereoCentre(atom, stereoAnalyser.new StereoCentre(atom, true), rOrS.toUpperCase(Locale.ROOT));
				atom.setStereoGroup(new StereoGroup(stereoType));
				return true;
			}
		}
		return false;
	}

	private boolean attemptAssignmentOfStereoCentreToFragment(Fragment fragment, String rOrS, String locant, StereoGroupType stereoType) throws StereochemistryException, StructureBuildingException {
		if (locant == null) {//undefined locant
			List<Atom> atomList = fragment.getAtomList();
			for (Atom potentialStereoAtom : atomList) {
				if (notExplicitlyDefinedStereoCentreMap.containsKey(potentialStereoAtom)){
					applyOrDeferStereoCentreDescriptor(potentialStereoAtom, rOrS, stereoType);
					notExplicitlyDefinedStereoCentreMap.remove(potentialStereoAtom);
					return true;
				}
			}
		}
		else{
			Atom potentialStereoAtom = fragment.getAtomByLocant(locant);
			if (potentialStereoAtom !=null && notExplicitlyDefinedStereoCentreMap.containsKey(potentialStereoAtom)){
				applyOrDeferStereoCentreDescriptor(potentialStereoAtom, rOrS, stereoType);
				notExplicitlyDefinedStereoCentreMap.remove(potentialStereoAtom);
				return true;
			}
			if (descriptorResolver != null && configurationDependentAtoms.remove(potentialStereoAtom)) {
				deferStereoCentreDescriptor(potentialStereoAtom, rOrS, stereoType);
				return true;
			}
		}
		return false;
	}

	private void applyOrDeferStereoCentreDescriptor(Atom atom, String rOrS, StereoGroupType stereoType) throws StereochemistryException, StructureBuildingException {
		if (descriptorResolver != null && (rOrS.equals("r") || rOrS.equals("s"))) {
			deferStereoCentreDescriptor(atom, rOrS, stereoType);
			return;
		}
		try {
			applyStereoChemistryToStereoCentre(atom, notExplicitlyDefinedStereoCentreMap.get(atom), rOrS);
			atom.setStereoGroup(new StereoGroup(stereoType));
		}
		catch (CipOrderingException e) {
			if (descriptorResolver == null) {
				throw e;
			}
			deferStereoCentreDescriptor(atom, rOrS, stereoType);
		}
	}

	private void deferStereoCentreDescriptor(Atom atom, String descriptor, StereoGroupType stereoType) {
		descriptorResolver.addDescriptor(atom, descriptor);
		atomToUnresolvedStereoGroup.put(atom, stereoType);
	}

	private boolean attemptAssignmentOfAxialStereoFragment(Fragment fragment,
														   BondStereoValue axialStereoVal,
														   String locant,
														   StereoGroupType groupType) throws StereochemistryException {
		if (locant == null) {//undefined locant
			for (Bond bond : fragment.getBondSet()) {
				if (!notExplicitlyDefinedAxialBondMap.containsKey(bond)) {
					continue;
				}
				setAxialStereo(bond, axialStereoVal, groupType);
				return true;
			}

			// interfragment bonds
			List<Bond> interFragmentBonds = sortInterFragmentBonds(state.fragManager.getInterFragmentBonds(fragment), fragment);
			for (Bond bond : interFragmentBonds) {
				if (!notExplicitlyDefinedAxialBondMap.containsKey(bond)) {
					continue;
				}
				setAxialStereo(bond, axialStereoVal, groupType);
				return true;
			}
		}
		else {
			Atom secondAtomInBond = null;
			Matcher compoundLocantMatcher = OpsinTools.MATCH_COMPOUND_LOCANT.matcher(locant);
			if (compoundLocantMatcher.find()) {
				secondAtomInBond = fragment.getAtomByLocant(compoundLocantMatcher.group(1));
				locant = compoundLocantMatcher.replaceAll("");
				if (secondAtomInBond == null) {
					return false;
				}
			}
			Atom firstAtomInBond = fragment.getAtomByLocant(locant);
			if (firstAtomInBond !=null){
				List<Bond> bonds = firstAtomInBond.getBonds();
				for (Bond bond : bonds) {
					if (secondAtomInBond != null && bond.getOtherAtom(firstAtomInBond) != secondAtomInBond) {
						continue;
					}
					if (!notExplicitlyDefinedAxialBondMap.containsKey(bond)) {
						continue;
					}
					setAxialStereo(bond, axialStereoVal, groupType);
					return true;
				}
			}
		}
		return false;
	}

	/**
	 * Assigns stereochemistry to a chain of cumulated double bonds that includes an atom of the given fragment.
	 * If a locant is given it must be that of an atom of the chain, otherwise a chain that is entirely within the fragment is preferred
	 * @param fragment
	 * @param axial true to look for a chain with axial chirality, false to look for one with cis/trans isomerism
	 * @param stereoVal null if the configuration is explicitly undefined
	 * @param locant
	 * @param isCisTrans
	 * @param groupType
	 * @return
	 * @throws CipOrderingException
	 */
	private boolean attemptAssignmentOfCumuleneStereoToFragment(Fragment fragment, boolean axial, BondStereoValue stereoVal, String locant, boolean isCisTrans, StereoGroupType groupType) throws CipOrderingException {
		Atom firstAtom = null;
		Atom secondAtom = null;
		if (locant != null) {
			Matcher compoundLocantMatcher = OpsinTools.MATCH_COMPOUND_LOCANT.matcher(locant);
			if (compoundLocantMatcher.find()) {
				secondAtom = fragment.getAtomByLocant(compoundLocantMatcher.group(1));
				if (secondAtom == null) {
					return false;
				}
				locant = compoundLocantMatcher.replaceAll("");
			}
			firstAtom = fragment.getAtomByLocant(locant);
			if (firstAtom == null) {
				return false;
			}
		}
		Cumulene cumulene = null;
		for (Cumulene candidate : notExplicitlyDefinedCumulenes) {
			if (candidate.isAxiallyChiral() != axial || (isCisTrans && !candidate.hasHydrogenAtBothEnds())) {
				continue;
			}
			if (firstAtom != null) {
				if (candidate.isReferredToBy(firstAtom, secondAtom)) {
					cumulene = candidate;
					break;
				}
			}
			else if (candidate.isConstitutionallyStereogenic()) {
				if (fragment.getAtomList().containsAll(candidate.getChain())) {
					cumulene = candidate;
					break;
				}
				if (cumulene == null && !Collections.disjoint(fragment.getAtomList(), candidate.getChain())) {
					cumulene = candidate;
				}
			}
		}
		if (cumulene == null) {
			return false;
		}
		if (stereoVal != null) {
			if (axial) {
				cumulene.setAxialChirality(stereoVal == BondStereoValue.RIGHT, new StereoGroup(groupType), pseudoasymmetricAxisLabeller);
			}
			else {
				cumulene.setCisTrans(stereoVal);
			}
		}
		notExplicitlyDefinedCumulenes.remove(cumulene);
		return true;
	}

	private void setAxialStereo(Bond bond, BondStereoValue axialSteroVal, StereoGroupType groupType) throws StereochemistryException {
		if (groupType == StereoGroupType.Rac || groupType == StereoGroupType.Rel) {
			throw new StereochemistryException("Racemic or relative axial stereochemistry is not currently supported");
		}
		if (axialSteroVal == null) {//explicitly undefined
			bond.setBondStereo(null);
		}
		else {
			Atom[] carriers = notExplicitlyDefinedAxialBondMap.get(bond).getOrderedStereoAtoms();
			bond.setBondStereoElement(carriers, axialSteroVal);
		}
		notExplicitlyDefinedAxialBondMap.remove(bond);
	}

	/**
	 * Assigns atom parity to the given atom in accordance with the CIP rules
	 * @param atom The stereoAtom
	 * @param stereoCentre
	 * @param rOrS The description given in the name
	 * @throws StructureBuildingException
	 * @throws StereochemistryException
	 */
	private void applyStereoChemistryToStereoCentre(Atom atom, StereoCentre stereoCentre, String rOrS) throws StructureBuildingException, StereochemistryException {
		List<Atom> cipOrderedAtoms =stereoCentre.getCipOrderedAtoms();
		if (cipOrderedAtoms.size()!=4){
			throw new StructureBuildingException("Only tetrahedral chirality is currently supported");
		}
		Atom[] atomRefs4 = new Atom[4];
		atomRefs4[0] = cipOrderedAtoms.get(cipOrderedAtoms.size()-1);
		for (int i = 0; i < cipOrderedAtoms.size() -1; i++) {//from highest to lowest (true for S) hence atomParity 1 for S
			atomRefs4[i+1] = cipOrderedAtoms.get(i);
		}
		if (rOrS.equals("R")) {
			atom.setAtomParity(atomRefs4, -1);
		}
		else if (rOrS.equals("S")) {
			atom.setAtomParity(atomRefs4, 1);
		}
		else{
			throw new StructureBuildingException("Unexpected stereochemistry type: " + rOrS);
		}
	}


	/**
	 * Handles E/Z stereochemistry and cis/trans in cases where cis/trans unambiguously corresponds to E/Z
	 * @param stereoChemistryEl
	 * @throws StructureBuildingException
	 * @throws StereochemistryException 
	 */
	private void assignStereoBond(Element stereoChemistryEl) throws StructureBuildingException, StereochemistryException {
		//generally the LAST group in this list will be the appropriate groups e.g. (2Z)-5-ethyl-6-methylhex-2-ene where the hex-2-ene is the appropriate group
		//we use the same algorithm as for unlocanted substitution so as to deprecate assignment into brackets
		Element parentSubBracketOrRoot = stereoChemistryEl.getParent();
		List<Fragment> possibleFragments = StructureBuildingMethods.findAlternativeFragments(parentSubBracketOrRoot);
		List<Element> adjacentGroupEls = OpsinTools.getDescendantElementsWithTagName(parentSubBracketOrRoot, GROUP_EL);
		for (int i = adjacentGroupEls.size()-1; i >=0; i--) {
			possibleFragments.add(adjacentGroupEls.get(i).getFrag());
		}
		String locant = stereoChemistryEl.getAttributeValue(LOCANT_ATR);
		String eOrZ = stereoChemistryEl.getAttributeValue(VALUE_ATR);
		boolean isCisTrans =false;
		if (stereoChemistryEl.getAttributeValue(TYPE_ATR).equals(CISORTRANS_TYPE_VAL)){
			isCisTrans =true;
			String cisOrTrans = stereoChemistryEl.getAttributeValue(VALUE_ATR);
			if (cisOrTrans.equalsIgnoreCase("cis")){
				eOrZ = "Z";
			}
			else if (cisOrTrans.equalsIgnoreCase("trans")){
				eOrZ = "E";
			}
			else{
				throw new StructureBuildingException("Unexpected cis/trans stereochemistry type: " +cisOrTrans);
			}
		}
		for (Fragment fragment : possibleFragments) {
			if (attemptAssignmentOfStereoBondToFragment(fragment, eOrZ, locant, isCisTrans)) {
				return;
			}
		}
		Element possibleWordParent = parentSubBracketOrRoot.getParent();
		if (possibleWordParent.getName().equals(WORD_EL) && possibleWordParent.getAttributeValue(TYPE_ATR).equals(WordType.substituent.toString())){
			//the element is in front of a substituent and may refer to the full group
			//i.e. the stereochemistry is in a different word to what it is applied to
			List<Element> words = OpsinTools.getChildElementsWithTagNameAndAttribute(possibleWordParent.getParent(), WORD_EL, TYPE_ATR, WordType.full.toString());
			for (Element word : words) {
				List<Element> possibleGroups = OpsinTools.getDescendantElementsWithTagName(word, GROUP_EL);
				for (int i = possibleGroups.size()-1; i >=0; i--) {
					if (attemptAssignmentOfStereoBondToFragment(possibleGroups.get(i).getFrag(), eOrZ, locant, isCisTrans)) {
						return;
					}
				}
			}
		}
		if (isCisTrans){
			throw new StereochemistryException("Could not find bond that: " + stereoChemistryEl.toXML() + " could refer unambiguously to");
		}
		else{
			throw new StereochemistryException("Could not find bond that: " + stereoChemistryEl.toXML() + " was referring to");
		}
	}


	private boolean assignAxialStereochem(Element stereoChemistryEl) throws StereochemistryException {
		String locant = stereoChemistryEl.getAttributeValue(LOCANT_ATR);
		String desc   = stereoChemistryEl.getAttributeValue(VALUE_ATR);
		
		BondStereoValue axialStereoVal = BondStereoValue.ofAxial(desc);
		if (axialStereoVal == null) {
			return false;
		}
		String group = stereoChemistryEl.getAttributeValue(STEREOGROUP_ATR);
		StereoGroupType groupType = group != null ? StereoGroupType.valueOf(group) : StereoGroupType.Abs;

		Element parentSubBracketOrRoot = stereoChemistryEl.getParent();
		List<Fragment> possibleFragments = StructureBuildingMethods.findAlternativeFragments(parentSubBracketOrRoot);
		List<Element> adjacentGroupEls = OpsinTools.getDescendantElementsWithTagName(parentSubBracketOrRoot, GROUP_EL);
		for (int i = adjacentGroupEls.size()-1; i >=0; i--) {
			possibleFragments.add(adjacentGroupEls.get(i).getFrag());
		}

		Element possibleWordParent = parentSubBracketOrRoot.getParent();
		if (possibleWordParent.getName().equals(WORD_EL) && possibleWordParent.getChild(0).equals(parentSubBracketOrRoot)) {
			//stereochemistry may be in a different word to what it is applied to
			for (Element word : OpsinTools.getNextSiblingsOfType(possibleWordParent, WORD_EL)) {
				List<Element> possibleGroups = OpsinTools.getDescendantElementsWithTagName(word, GROUP_EL);
				for (int k = possibleGroups.size() - 1; k >= 0; k--) {
					possibleFragments.add(possibleGroups.get(k).getFrag());
				}
			}
		}

		for (Fragment fragment : possibleFragments) {
			if (attemptAssignmentOfCumuleneStereoToFragment(fragment, true, axialStereoVal, locant, false, groupType)) {
				return true;
			}
			if (attemptAssignmentOfAxialStereoFragment(fragment, axialStereoVal, locant, groupType)) {
				return true;
			}
		}

		return false;
	}


	private boolean attemptAssignmentOfStereoBondToFragment(Fragment fragment, String eOrZ, String locant, boolean isCisTrans) throws StereochemistryException {
		final String unmodifiedLocant = locant;
		if (locant == null){//undefined locant
			Set<Bond> bondSet = fragment.getBondSet();
			for (Bond potentialBond : bondSet) {
				if (notExplicitlyDefinedStereoBondMap.containsKey(potentialBond) && (!isCisTrans || cisTransUnambiguousOnBond(potentialBond))){
					applyOrDeferStereoBondDescriptor(potentialBond, eOrZ);
					notExplicitlyDefinedStereoBondMap.remove(potentialBond);
					return true;
				}
			}
			List<Bond> sortedInterFragmentBonds = sortInterFragmentBonds(state.fragManager.getInterFragmentBonds(fragment), fragment);
			for (Bond potentialBond : sortedInterFragmentBonds) {
				if (notExplicitlyDefinedStereoBondMap.containsKey(potentialBond) && (!isCisTrans || cisTransUnambiguousOnBond(potentialBond))){
					applyOrDeferStereoBondDescriptor(potentialBond, eOrZ);
					notExplicitlyDefinedStereoBondMap.remove(potentialBond);
					return true;
				}
			}
		}
		else{
			Atom secondAtomInBond = null;
			Matcher compoundLocantMatcher = OpsinTools.MATCH_COMPOUND_LOCANT.matcher(locant);
			if (compoundLocantMatcher.find()) {
				secondAtomInBond = fragment.getAtomByLocant(compoundLocantMatcher.group(1));
				locant = compoundLocantMatcher.replaceAll("");
				if (secondAtomInBond == null) {
					return false;
				}
			}
			Atom firstAtomInBond = fragment.getAtomByLocant(locant);
			if (firstAtomInBond !=null){
				List<Bond> bonds = firstAtomInBond.getBonds();
				for (Bond potentialBond : bonds) {
					if (secondAtomInBond != null && potentialBond.getOtherAtom(firstAtomInBond) != secondAtomInBond) {
						continue;
					}
					if (notExplicitlyDefinedStereoBondMap.containsKey(potentialBond) && (!isCisTrans || cisTransUnambiguousOnBond(potentialBond))){
						applyOrDeferStereoBondDescriptor(potentialBond, eOrZ);
						notExplicitlyDefinedStereoBondMap.remove(potentialBond);
						return true;
					}
					if (isCisTrans && notExplicitlyDefinedStereoBondMap.containsKey(potentialBond)) {
						Atom[] atomRefs4 = findChainContinuations(potentialBond);
						if (atomRefs4 != null) {//e.g. 9-cis-retinoic acid, cis/trans relates the chain
							potentialBond.setBondStereoElement(atomRefs4, eOrZ.equals("E") ? BondStereoValue.TRANS : BondStereoValue.CIS);
							notExplicitlyDefinedStereoBondMap.remove(potentialBond);
							return true;
						}
					}
					if (descriptorResolver != null && !isCisTrans && configurationDependentBonds.remove(potentialBond)) {
						if (!eOrZ.equals("EZ")) {
							descriptorResolver.addDescriptor(potentialBond, eOrZ);
						}
						return true;
					}
				}
			}
		}
		BondStereoValue cisOrTrans = eOrZ.equals("EZ") ? null : eOrZ.equals("E") ? BondStereoValue.TRANS : BondStereoValue.CIS;
		return attemptAssignmentOfCumuleneStereoToFragment(fragment, false, cisOrTrans, unmodifiedLocant, isCisTrans, StereoGroupType.Abs);
	}

	private void applyOrDeferStereoBondDescriptor(Bond bond, String eOrZ) throws StereochemistryException {
		try {
			applyStereoChemistryToStereoBond(bond, notExplicitlyDefinedStereoBondMap.get(bond), eOrZ);
		}
		catch (CipOrderingException e) {
			if (descriptorResolver == null || eOrZ.equals("EZ")) {
				throw e;
			}
			descriptorResolver.addDescriptor(bond, eOrZ);
		}
	}

	/**
	 * Does the stereoBond have a hydrogen connected to both ends of it.
	 * If not it is ambiguous when used in conjunction with cis/trans and E/Z should be used.
	 * @param potentialBond
	 * @return
	 */
	static boolean cisTransUnambiguousOnBond(Bond potentialBond) {
		List<Atom> neighbours1 = potentialBond.getFromAtom().getAtomNeighbours();
		boolean foundHydrogen1 =false;
		for (Atom neighbour : neighbours1) {
			if (neighbour.getElement() == ChemEl.H){
				foundHydrogen1 =true;
			}
		}
		
		List<Atom> neighbours2 = potentialBond.getToAtom().getAtomNeighbours();
		boolean foundHydrogen2 =false;
		for (Atom neighbour : neighbours2) {
			if (neighbour.getElement() == ChemEl.H){
				foundHydrogen2 =true;
			}
		}
		return (foundHydrogen1 && foundHydrogen2);
	}


	/**
	 * Finds the atoms that continue the numbered chain at each end of a double bond between consecutively numbered atoms
	 * e.g. for the 9,10 bond of a retinoid these are the atoms 8 and 11.
	 * cis/trans relate these atoms, rather than hydrogens, in the names of polyenes such as the retinoids and carotenoids
	 * @param bond
	 * @return An atomRefs4 of continuation/bond atom/bond atom/continuation, or null if the chain does not continue at both ends
	 */
	private static Atom[] findChainContinuations(Bond bond) {
		Atom a1 = bond.getFromAtom();
		Atom a2 = bond.getToAtom();
		Fragment frag = a1.getFrag();
		if (frag != a2.getFrag()) {
			return null;
		}
		int[] positions = new int[2];
		String primes = null;
		Atom[] bondAtoms = {a1, a2};
		for (int i = 0; i < 2; i++) {
			String locant = bondAtoms[i].getFirstLocant();
			if (locant == null) {
				return null;
			}
			Matcher m = MATCH_NUMERIC_LOCANT.matcher(locant);
			if (!m.matches() || (primes != null && !primes.equals(m.group(2)))) {
				return null;
			}
			positions[i] = Integer.parseInt(m.group(1));
			primes = m.group(2);
		}
		if (Math.abs(positions[0] - positions[1]) != 1) {
			return null;
		}
		Atom[] atomRefs4 = new Atom[4];
		for (int i = 0; i < 2; i++) {
			int adjacentPosition = positions[i] < positions[1 - i] ? positions[i] - 1 : positions[i] + 1;
			Atom continuation = frag.getAtomByLocant(adjacentPosition + primes);
			if (continuation == null || continuation.getBondToAtom(bondAtoms[i]) == null) {
				return null;
			}
			atomRefs4[i == 0 ? 0 : 3] = continuation;
			atomRefs4[i + 1] = bondAtoms[i];
		}
		return atomRefs4[0] != atomRefs4[3] ? atomRefs4 : null;
	}

	/**
	 * Sorts bonds such that those originating from the given fragment are preferred
	 * @param interFragmentBonds A set of interFragment Bonds
	 * @param preferredOriginatingFragment 
	 * @return A sorted list
	 */
	private List<Bond> sortInterFragmentBonds(Set<Bond> interFragmentBonds, Fragment preferredOriginatingFragment) {
		List<Bond> interFragmentBondList = new ArrayList<>();
		for (Bond bond : interFragmentBonds) {
			if (bond.getFromAtom().getFrag() ==preferredOriginatingFragment){
				interFragmentBondList.add(0, bond);
			}
			else{
				interFragmentBondList.add(bond);
			}
		}
		return interFragmentBondList;
	}


	/**
	 * Assigns bondstereo to the given bond in accordance with the CIP rules
	 * @param bond The stereobond
	 * @param stereoBond
	 * @param eOrZ The stereo description given in the name
	 * @throws StereochemistryException 
	 */
	private void applyStereoChemistryToStereoBond(Bond bond, StereoBond stereoBond, String eOrZ ) throws StereochemistryException {
		List<Atom> stereoBondAtoms = stereoBond.getOrderedStereoAtoms();
		//stereoBondAtoms contains the higher priority atom at one end, the two bond atoms and the higher priority atom at the other end
		Atom[] atomRefs4 = new Atom[4];
		atomRefs4[0] = stereoBondAtoms.get(0);
		atomRefs4[1] = stereoBondAtoms.get(1);
		atomRefs4[2] = stereoBondAtoms.get(2);
		atomRefs4[3] = stereoBondAtoms.get(3);
		if (eOrZ.equals("E")){
			bond.setBondStereoElement(atomRefs4, BondStereoValue.TRANS);
		}
		else if (eOrZ.equals("Z")){
			bond.setBondStereoElement(atomRefs4, BondStereoValue.CIS);
		}
		else if (eOrZ.equals("EZ")){
			bond.setBondStereo(null);
		}
		else if (eOrZ.equals("seqCis") || eOrZ.equals("seqTrans")) {
			//only applicable if CIP rule 5 is required
			throw new StereochemistryException(eOrZ + " was used to describe a double bond that should be described by E/Z");
		}
		else{
			throw new IllegalArgumentException("Unexpected stereochemistry type: " + eOrZ);
		}
	}
	
	/**
	 * Searches for instances of two tetrahedral stereocentres/psuedo-stereocentres
	 * then sets their configuration such that the substituents at these centres are cis or trans to each other
	 * @param stereoChemistryEl
	 * @param allowAlreadyDefinedCentres whether cis/trans may be checked against two already defined stereocentres
	 * @return
	 * @throws StructureBuildingException
	 */
	private boolean assignCisTransOnRing(Element stereoChemistryEl, boolean allowAlreadyDefinedCentres) throws StructureBuildingException {
		if (stereoChemistryEl.getAttribute(LOCANT_ATR) != null) {
			return false;
		}
		Element parentSubBracketOrRoot = stereoChemistryEl.getParent();
		List<Fragment> possibleFragments = StructureBuildingMethods.findAlternativeFragments(parentSubBracketOrRoot);
		List<Element> adjacentGroupEls = OpsinTools.getDescendantElementsWithTagName(parentSubBracketOrRoot, GROUP_EL);
		for (int i = adjacentGroupEls.size()-1; i >=0; i--) {
			possibleFragments.add(adjacentGroupEls.get(i).getFrag());
		}
		for (Fragment fragment : possibleFragments) {
			if (attemptAssignmentOfCisTransRingStereoToFragment(fragment, stereoChemistryEl, allowAlreadyDefinedCentres)){
				return true;
			}
		}

		Element possibleWordParent = parentSubBracketOrRoot.getParent();
		if (possibleWordParent.getName().equals(WORD_EL) && possibleWordParent.getChild(0).equals(parentSubBracketOrRoot)){
			//stereochemistry is in a different word to what it is applied to
			List<Element> words = OpsinTools.getNextSiblingsOfType(possibleWordParent, WORD_EL);
			for (Element word : words) {
				List<Element> possibleGroups = OpsinTools.getDescendantElementsWithTagName(word, GROUP_EL);
				for (int i = possibleGroups.size()-1; i >=0; i--) {
					if (attemptAssignmentOfCisTransRingStereoToFragment(possibleGroups.get(i).getFrag(), stereoChemistryEl, allowAlreadyDefinedCentres)) {
						return true;
					}
				}
			}
		}
		return false;
	}


	private boolean attemptAssignmentOfCisTransRingStereoToFragment(Fragment fragment, Element stereoChemistryEl, boolean allowAlreadyDefinedCentres) throws StructureBuildingException {
		List<Atom> atomList = fragment.getAtomList();
		List<Atom> chosenStereoAtoms = new ArrayList<>();
		List<Atom> stereoAtomsWithTwoNonHydrogen = new ArrayList<>();
		for (Atom potentialStereoAtom : atomList) {
			if (potentialStereoAtom.getAtomIsInACycle()){
				List<Atom> neighbours = potentialStereoAtom.getAtomNeighbours();
				if (neighbours.size() == 4) {
					int hydrogenCount = 0;
					int acylicOrNotInFrag = 0;
					for (Atom neighbour : neighbours) {
						if (neighbour.getElement() == ChemEl.H) {
							hydrogenCount++;
						}
						if (!neighbour.getAtomIsInACycle() || !atomList.contains(neighbour)) {
							acylicOrNotInFrag++;
						}
					}
					if (hydrogenCount == 1 || (hydrogenCount == 0 && acylicOrNotInFrag == 1)) {
						chosenStereoAtoms.add(potentialStereoAtom);
					}
					else if (hydrogenCount == 0 && acylicOrNotInFrag == 2 && notExplicitlyDefinedStereoCentreMap.containsKey(potentialStereoAtom)) {
						stereoAtomsWithTwoNonHydrogen.add(potentialStereoAtom);
					}
				}
			}
		}
		boolean chooseAtomByCip = false;
		if (chosenStereoAtoms.size() < 2 && chosenStereoAtoms.size() + stereoAtomsWithTwoNonHydrogen.size() == 2) {
			chosenStereoAtoms.addAll(stereoAtomsWithTwoNonHydrogen);
			chooseAtomByCip = true;
		}
		if (chosenStereoAtoms.size() == 2) {
			Atom a1 = chosenStereoAtoms.get(0);
			Atom a2 = chosenStereoAtoms.get(1);
			Set<Atom> atomPair = new HashSet<>(chosenStereoAtoms);
			if (ringAtomPairsUsedForCisTrans.contains(atomPair)) {
				return false;
			}
			if (!allowAlreadyDefinedCentres && a1.getAtomParity() != null && a2.getAtomParity() != null) {
				return false;
			}

			Set<Bond> peripheryBonds = determinePeripheryBonds(fragment);
			List<List<Atom>> paths = CycleDetector.getPathBetweenAtomsUsingBonds(a1, a2, peripheryBonds);
			if (paths.size() != 2) {
				return false;
			}
			String cisOrTrans = stereoChemistryEl.getAttributeValue(VALUE_ATR);
			if (a1.getAtomParity() != null && a2.getAtomParity() != null){
				//both stereocentres are already defined e.g. cis-(1R,2S)-cyclohexane-1,2-diol, so cis/trans can only be checked against them
				if (!cisTransOnRingAgreesWithParities(a1, a2, paths, atomList, cisOrTrans, chooseAtomByCip)) {
					throw new StereochemistryException(cisOrTrans + " contradicts the configuration of the stereocentres it relates");
				}
				ringAtomPairsUsedForCisTrans.add(atomPair);
				return true;
			}
			applyStereoChemistryToCisTransOnRing(a1, a2, paths, atomList, cisOrTrans, chooseAtomByCip);
			ringAtomPairsUsedForCisTrans.add(atomPair);
			notExplicitlyDefinedStereoCentreMap.remove(chosenStereoAtoms.get(0));
			notExplicitlyDefinedStereoCentreMap.remove(chosenStereoAtoms.get(1));
			if (chooseAtomByCip) {
				state.addIsAmbiguous("Ring cis/trans applied to stereocenter where no hydrogen was present. Cahn-Ingold-Prelog rules used to determine which substituents are cis/trans, but other conventions may be in use");
			}
			return true;
		}
		return false;
	}

	private Set<Bond> determinePeripheryBonds(Fragment fragment) {
		List<Ring> rings = SSSRFinder.getSetOfSmallestRings(fragment);
		FusedRingNumberer.setupAdjacentFusedRingProperties(rings);
		Set<Bond> bondsToConsider = new HashSet<>();
		for (Ring ring : rings) {
			for (Bond bond : ring.getBondList()) {
				bondsToConsider.add(bond);
			}
		}
		for (Ring ring : rings) {
			bondsToConsider.removeAll(ring.getFusedBonds());
		}
		return bondsToConsider;
	}

	private void applyStereoChemistryToCisTransOnRing(Atom a1, Atom a2, List<List<Atom>> paths, List<Atom> fragmentAtoms, String cisOrTrans, boolean chooseAtomByCip) throws StructureBuildingException {
		Atom[] atomRefs4a1 = cisTransOnRingAtomRefs4(a1, a2, paths, false, fragmentAtoms, chooseAtomByCip);
		Atom[] atomRefs4a2 = cisTransOnRingAtomRefs4(a2, a1, paths, true, fragmentAtoms, chooseAtomByCip);
		boolean enantiomer =false;
		if (a1.getAtomParity()!=null){
			if (!checkEquivalencyOfAtomsRefs4AndParity(atomRefs4a1, 1, a1.getAtomParity().getAtomRefs4(), a1.getAtomParity().getParity())){
				enantiomer=true;
			}
		}
		else if (a2.getAtomParity()!=null){
			if (cisOrTrans.equals("cis")){
				if (!checkEquivalencyOfAtomsRefs4AndParity(atomRefs4a2, -1, a2.getAtomParity().getAtomRefs4(), a2.getAtomParity().getParity())){
					enantiomer=true;
				}
			}
			else if (cisOrTrans.equals("trans")){
				if (!checkEquivalencyOfAtomsRefs4AndParity(atomRefs4a2, 1, a2.getAtomParity().getAtomRefs4(), a2.getAtomParity().getParity())){
					enantiomer=true;
				}
			}
		}
		if (enantiomer){
			if (cisOrTrans.equals("cis")){
				a1.setAtomParity(atomRefs4a1, -1);
				a2.setAtomParity(atomRefs4a2, 1);
			}
			else if (cisOrTrans.equals("trans")){
				a1.setAtomParity(atomRefs4a1, -1);
				a2.setAtomParity(atomRefs4a2, -1);
			}
		}
		else{
			if (cisOrTrans.equals("cis")){
				a1.setAtomParity(atomRefs4a1, 1);
				a2.setAtomParity(atomRefs4a2, -1);
			}
			else if (cisOrTrans.equals("trans")){
				a1.setAtomParity(atomRefs4a1, 1);
				a2.setAtomParity(atomRefs4a2, 1);
			}
		}
	}

	/**
	 * Checks whether cis/trans agrees with the atom parities already assigned to both ring stereocentres
	 * e.g. cis-(1S,2S)-1,2-dimethylcyclohexane is contradictory as (1S,2S) is the trans isomer
	 */
	private boolean cisTransOnRingAgreesWithParities(Atom a1, Atom a2, List<List<Atom>> paths, List<Atom> fragmentAtoms, String cisOrTrans, boolean chooseAtomByCip) throws StructureBuildingException {
		Atom[] atomRefs4a1 = cisTransOnRingAtomRefs4(a1, a2, paths, false, fragmentAtoms, chooseAtomByCip);
		Atom[] atomRefs4a2 = cisTransOnRingAtomRefs4(a2, a1, paths, true, fragmentAtoms, chooseAtomByCip);
		AtomParity parity1 = a1.getAtomParity();
		AtomParity parity2 = a2.getAtomParity();
		boolean a1Positive = checkEquivalencyOfAtomsRefs4AndParity(atomRefs4a1, 1, parity1.getAtomRefs4(), parity1.getParity());
		boolean a2Positive = checkEquivalencyOfAtomsRefs4AndParity(atomRefs4a2, 1, parity2.getAtomRefs4(), parity2.getParity());
		//cis corresponds to opposite parities with this atomRefs4 ordering, trans to the same parities, as in applyStereoChemistryToCisTransOnRing
		return cisOrTrans.equals("cis") ? a1Positive != a2Positive : a1Positive == a2Positive;
	}

	/**
	 * Orders the neighbours of a ring stereocentre as: other substituent, cis/trans reference substituent, then the first atom on each of the two ring paths to the other stereocentre
	 * @param stereoAtom
	 * @param otherStereoAtom
	 * @param paths the two ring paths from the first stereocentre to the second
	 * @param fromPathEnd true if stereoAtom is at the end of the paths
	 * @param fragmentAtoms
	 * @param chooseAtomByCip
	 * @return
	 * @throws StructureBuildingException
	 */
	private Atom[] cisTransOnRingAtomRefs4(Atom stereoAtom, Atom otherStereoAtom, List<List<Atom>> paths, boolean fromPathEnd, List<Atom> fragmentAtoms, boolean chooseAtomByCip) throws StructureBuildingException {
		List<Atom> neighbours = stereoAtom.getAtomNeighbours();
		Atom[] atomRefs4 = new Atom[4];
		List<Atom> path1 = paths.get(0);
		List<Atom> path2 = paths.get(1);
		Atom firstPathAtom = path1.size() > 0 ? path1.get(fromPathEnd ? path1.size() - 1 : 0) : otherStereoAtom;
		atomRefs4[2] = firstPathAtom;
		Atom secondPathAtom = path2.size() > 0 ? path2.get(fromPathEnd ? path2.size() - 1 : 0) : otherStereoAtom;
		atomRefs4[3] = secondPathAtom;
		neighbours.remove(firstPathAtom);
		neighbours.remove(secondPathAtom);
		if (firstPathAtom.equals(secondPathAtom)){
			throw new StructureBuildingException("OPSIN Bug: cannot assign cis/trans on ring stereochemistry");
		}
		if (chooseAtomByCip) {
			atomRefs4[1] = getLowestCip(stereoAtom, neighbours);
		}
		else {
			atomRefs4[1] = getHydrogenOrAcyclicOrOutsideOfFragment(neighbours, fragmentAtoms);
		}
		if (atomRefs4[1] == null){
			throw new StructureBuildingException("OPSIN Bug: cannot assign cis/trans on ring stereochemistry");
		}
		neighbours.remove(atomRefs4[1]);
		atomRefs4[0] = neighbours.get(0);
		return atomRefs4;
	}
	
	private Atom getLowestCip(Atom a, List<Atom> atomsToConsider) {
		try {
			List<Atom> neigh = new CipSequenceRules(a).getNeighbouringAtomsInCipOrder();
			for (Atom atom : neigh) {
				if (!atomsToConsider.contains(atom)) {
					continue;
				}
				return atom;
			}
		} catch (CipOrderingException e) {
			LOG.debug(e.getMessage(), e);
		}
		return null;
	}

	private Atom getHydrogenOrAcyclicOrOutsideOfFragment(List<Atom> atoms, List<Atom> fragmentAtoms) {
		for (Atom atom : atoms) {
			if (atom.getElement() == ChemEl.H){
				return atom;
			}
		}
		for (Atom atom : atoms) {
			if (!atom.getAtomIsInACycle() || !fragmentAtoms.contains(atom)){
				return atom;
			}
		}		
		return null;
	}

	/**
	 * Handles assignment of alpha and beta stereochemistry to appropriate ring systems
	 * Currently these are only assignable to natural products
	 * Xi (unknown) stereochemistry is applicable to any tetrahedral centre, double bond or chirality axis
	 * @param stereoChemistryEl
	 * @throws StructureBuildingException
	 */
	private void assignAlphaBetaXiStereochem(Element stereoChemistryEl) throws StructureBuildingException {
		Element parentSubBracketOrRoot = stereoChemistryEl.getParent();
		List<Fragment> possibleFragments = StructureBuildingMethods.findAlternativeFragments(parentSubBracketOrRoot);
		Fragment substituentGroup =null;
		if (parentSubBracketOrRoot.getName().equals(SUBSTITUENT_EL)){
			substituentGroup = parentSubBracketOrRoot.getFirstChildElement(GROUP_EL).getFrag();
		}
		List<Element> adjacentGroupEls = OpsinTools.getDescendantElementsWithTagName(parentSubBracketOrRoot, GROUP_EL);
		for (int i = adjacentGroupEls.size()-1; i >=0; i--) {
			possibleFragments.add(adjacentGroupEls.get(i).getFrag());
		}
		String locant = stereoChemistryEl.getAttributeValue(LOCANT_ATR);
		String alphaOrBeta = stereoChemistryEl.getAttributeValue(VALUE_ATR);
		for (Fragment fragment : possibleFragments) {
			Atom potentialStereoAtom = fragment.getAtomByLocant(locant);
			if (potentialStereoAtom !=null && atomStereoCentreMap.containsKey(potentialStereoAtom)){//same stereocentre can be defined twice e.g. one subsituent alpha the other beta
				if (alphaOrBeta.equals("xi")){
					potentialStereoAtom.setAtomParity(null);
				}
				else {
					String alphaBetaClockWiseAtomOrdering = fragment.getTokenEl().getAttributeValue(ALPHABETACLOCKWISEATOMORDERING_ATR);
					if (alphaBetaClockWiseAtomOrdering==null){
						throw new StructureBuildingException("Identified fragment is not known to be able to support alpha/beta stereochemistry");
					}
					if (fragment.getTokenEl().getAttribute(ENANTIOMER_ATR) != null) {//ent- inverts all alpha/beta
						alphaOrBeta = alphaOrBeta.equals("alpha") ? "beta" : "alpha";
					}
					applyAlphaBetaStereochemistryToStereoCentre(potentialStereoAtom, fragment, alphaBetaClockWiseAtomOrdering, alphaOrBeta, substituentGroup, stereoChemistryEl);
				}
				notExplicitlyDefinedStereoCentreMap.remove(potentialStereoAtom);
				return;
			}
			if (alphaOrBeta.equals("xi") && attemptToLeaveStereoUndefined(fragment, locant)) {
				return;
			}
		}
		throw new StructureBuildingException("Could not find atom that: " + stereoChemistryEl.toXML() + " appeared to be referring to");
	}


	/**
	 * Handles xi (unknown) stereochemistry of a double bond, cumulene or biaryl axis
	 * @param fragment
	 * @param locant
	 * @return Whether the locant refers to such a unit
	 * @throws StereochemistryException
	 */
	private boolean attemptToLeaveStereoUndefined(Fragment fragment, String locant) throws StereochemistryException {
		if (attemptAssignmentOfStereoBondToFragment(fragment, "EZ", locant, false) ||
				attemptAssignmentOfCumuleneStereoToFragment(fragment, true, null, locant, false, StereoGroupType.Abs)) {
			return true;
		}
		return attemptAssignmentOfAxialStereoFragment(fragment, null, locant, StereoGroupType.Abs);
	}


	/**
	 * Converts the alpha/beta descriptor into an atomRefs4 and parity.
	 * The ordering of atoms in the atomsRefs4 is determined by using the two adjacent atoms along the rings edge as defined by ALPHABETACLOCKWISEATOMORDERING_ATR.
	 * by what atom is also part of the ring or is a hydrogen
	 * and by the substituent atom (as determined by the optional substituentGroup group parameter or by being a non-hydrogen)
	 * @param stereoAtom
	 * @param fragment
	 * @param alphaBetaClockWiseAtomOrdering
	 * @param alphaOrBeta
	 * @param substituentGroup 
	 * @param stereoChemistryEl
	 * @throws StructureBuildingException
	 */
	private void applyAlphaBetaStereochemistryToStereoCentre(Atom stereoAtom, Fragment fragment, String alphaBetaClockWiseAtomOrdering, String alphaOrBeta, Fragment substituentGroup, Element stereoChemistryEl) throws StructureBuildingException {
		List<String> ringOrder = StringTools.arrayToList(alphaBetaClockWiseAtomOrdering.split("/"));
		int positionInList = ringOrder.indexOf(stereoAtom.getFirstLocant());
		if (stereoAtom.getAtomIsInACycle() && positionInList!=-1){
			Atom[] atomRefs4 = new Atom[4];
			List<Atom> neighbours = stereoAtom.getAtomNeighbours();
			if (neighbours.size()==4){
				int previousIndice = positionInList==0 ? ringOrder.size()-1: positionInList -1;
				int nextindice = positionInList==ringOrder.size()-1? 0: positionInList +1;
				atomRefs4[0] = fragment.getAtomByLocantOrThrow(ringOrder.get(previousIndice));
				atomRefs4[3] = fragment.getAtomByLocantOrThrow(ringOrder.get(nextindice));
				if (!neighbours.remove(atomRefs4[0]) || !neighbours.remove(atomRefs4[3])) {//e.g. bond was broken by seco
					throw new StructureBuildingException("Unsupported stereocentre type for alpha/beta stereochemistry");
				}
				Atom a1 =neighbours.get(0);
				Atom a2 =neighbours.get(1);
				if ((fragment.getAtomList().contains(a1) && ringOrder.contains(a1.getFirstLocant()))){
					atomRefs4[1]=a1;
					atomRefs4[2]=a2;
				}
				else if ((fragment.getAtomList().contains(a2) && ringOrder.contains(a2.getFirstLocant()))){
					atomRefs4[1]=a2;
					atomRefs4[2]=a1;
				}
				else if (Boolean.TRUE.equals(a1.getProperty(Atom.IS_INTERIOR_RING_ATOM))) {
					atomRefs4[1]=a1;
					atomRefs4[2]=a2;
				}
				else if (Boolean.TRUE.equals(a2.getProperty(Atom.IS_INTERIOR_RING_ATOM))) {
					atomRefs4[1]=a2;
					atomRefs4[2]=a1;
				}
				else if (a1.getElement() == ChemEl.H && a2.getElement() != ChemEl.H){
					atomRefs4[1]=a2;
					atomRefs4[2]=a1;
				}
				else if (a2.getElement() == ChemEl.H && a1.getElement() != ChemEl.H){
					atomRefs4[1]=a1;
					atomRefs4[2]=a2;
				}
				else if (substituentGroup !=null && fragment !=substituentGroup && substituentGroup.getAtomList().contains(a1)){
					atomRefs4[1]=a1;
					atomRefs4[2]=a2;
				}
				else if (substituentGroup !=null && fragment !=substituentGroup && substituentGroup.getAtomList().contains(a2)){
					atomRefs4[1]=a2;
					atomRefs4[2]=a1;
				}
				else if (refersToSuffix(stereoChemistryEl, fragment) && isPrefixSubstituent(a1, fragment) != isPrefixSubstituent(a2, fragment)) {//e.g. 17beta-methylandrostan-17alpha-yl
					boolean a1IsPrefix = isPrefixSubstituent(a1, fragment);
					atomRefs4[1]= a1IsPrefix ? a2 : a1;
					atomRefs4[2]= a1IsPrefix ? a1 : a2;
				}
				else{
					throw new StructureBuildingException("alpha/beta stereochemistry could not be determined at position " +stereoAtom.getFirstLocant());
				}
				AtomParity previousAtomParity = stereoAtom.getAtomParity();
				if (alphaOrBeta.equals("alpha")){
					stereoAtom.setAtomParity(atomRefs4, 1);
				}
				else if (alphaOrBeta.equals("beta")){
					stereoAtom.setAtomParity(atomRefs4, -1);
				}
				else{
					throw new StructureBuildingException("OPSIN Bug: malformed alpha/beta stereochemistry value");
				}
				if (!notExplicitlyDefinedStereoCentreMap.containsKey(stereoAtom)){//stereocentre has already been defined, need to check for contradiction!
					AtomParity newAtomParity =stereoAtom.getAtomParity();
					if (previousAtomParity == null){
						if (newAtomParity != null){
							throw new StructureBuildingException("contradictory alpha/beta stereochemistry at position " +stereoAtom.getFirstLocant());
						}
					}
					else if (newAtomParity == null){
						if (previousAtomParity != null){
							throw new StructureBuildingException("contradictory alpha/beta stereochemistry at position " +stereoAtom.getFirstLocant());
						}
					}
					else if (!checkEquivalencyOfAtomsRefs4AndParity(previousAtomParity.getAtomRefs4(), previousAtomParity.getParity(), newAtomParity.getAtomRefs4(), newAtomParity.getParity())){
						throw new StructureBuildingException("contradictory alpha/beta stereochemistry at position " +stereoAtom.getFirstLocant());
					}
				}
			}
			else{
				throw new StructureBuildingException("Unsupported stereocentre type for alpha/beta stereochemistry");
			}
		}
		else{
			throw new StructureBuildingException("Unsupported stereocentre type for alpha/beta stereochemistry");
		}
	}


	/**
	 * Is the stereochemistry between the fragment's group and one of its suffixes
	 * @param stereoChemistryEl
	 * @param fragment
	 * @return
	 */
	private static boolean refersToSuffix(Element stereoChemistryEl, Fragment fragment) {
		Element group = fragment.getTokenEl();
		Element parent = stereoChemistryEl.getParent();
		return parent == group.getParent() && parent.indexOf(stereoChemistryEl) > parent.indexOf(group);
	}

	/**
	 * Is the atom part of a substituent cited in front of the fragment's group, as opposed to being from a suffix or what the fragment is a substituent of
	 * @param atom
	 * @param fragment
	 * @return
	 */
	private static boolean isPrefixSubstituent(Atom atom, Fragment fragment) {
		Element fragmentSubOrRoot = fragment.getTokenEl().getParent();
		for (Element el = OpsinTools.getPreviousSibling(fragmentSubOrRoot); el != null; el = OpsinTools.getPreviousSibling(el)) {
			for (Element group : OpsinTools.getDescendantElementsWithTagName(el, GROUP_EL)) {
				if (group.getFrag().getAtomList().contains(atom)) {
					return true;
				}
			}
		}
		return false;
	}

	/**
	 * Applies carbohydate configurational prefixes to the appropriate carbohydrateStem
	 * @param carbohydrateGroup 
	 * @param carbohydrateStereoChemistryEls
	 * @throws StructureBuildingException 
	 */
	private void assignCarbohydratePrefixStereochem(Element carbohydrateGroup, List<Element> carbohydrateStereoChemistryEls) throws StructureBuildingException {
		Fragment carbohydrate = carbohydrateGroup.getFrag();
		Set<Atom> atoms = notExplicitlyDefinedStereoCentreMap.keySet();
		List<Atom> stereocentresInCarbohydrate = new ArrayList<>();
		for (Atom atom : atoms) {
			if (carbohydrate.getAtomByID(atom.getID())!=null){
				Boolean isAnomeric = atom.getProperty(Atom.ISANOMERIC);
				if (isAnomeric ==null || !isAnomeric) {
					stereocentresInCarbohydrate.add(atom);
				}
			}
		}
		//stereoconfiguration is specified from the farthest from C-1 to nearest to C-1
		//but it is easier to set it the other way around hence this reverse
		Collections.reverse(carbohydrateStereoChemistryEls);
		List<String> stereocentreConfiguration = new ArrayList<>();
		for (Element carbohydrateStereoChemistryEl: carbohydrateStereoChemistryEls) {
			String[] values = carbohydrateStereoChemistryEl.getAttributeValue(VALUE_ATR).split("/");
			Collections.addAll(stereocentreConfiguration, values);
		}
		
		if (stereocentresInCarbohydrate.size() != stereocentreConfiguration.size()){
			throw new StructureBuildingException("Disagreement between number of stereocentres on carbohydrate: " + stereocentresInCarbohydrate.size() + " and centres defined by configurational prefixes: " + stereocentreConfiguration.size());
		}
		Collections.sort(stereocentresInCarbohydrate, new FragmentTools.SortByLocants());
		for (int i = 0; i < stereocentresInCarbohydrate.size(); i++) {
			Atom stereoAtom =stereocentresInCarbohydrate.get(i);
			String configuration = stereocentreConfiguration.get(i);
			if (configuration.equals("r")){
				AtomParity atomParity = stereoAtom.getAtomParity();
				if (atomParity ==null){
					throw new RuntimeException("OPSIN bug: stereochemistry was not defined on a carbohydrate stem, but it should been");
				}
				//do nothing, r by default
			}
			else if (configuration.equals("l")){
				AtomParity atomParity = stereoAtom.getAtomParity();
				if (atomParity ==null){
					throw new RuntimeException("OPSIN bug: stereochemistry was not defined on a carbohydrate stem, but it should been");
				}
				atomParity.setParity(-atomParity.getParity());
			}
			else if (configuration.equals("?")){
				stereoAtom.setAtomParity(null);
			}
			else{
				throw new RuntimeException("OPSIN bug: unexpected carbohydrate stereochemistry configuration: " + configuration);
			}
			notExplicitlyDefinedStereoCentreMap.remove(stereoAtom);
		}
	}
	
	/**
	 * Applies a configurational prefix to a chain that is not named as a carbohydrate (2-Carb-16.4.1) e.g. D-arabino-1,2,3,4-tetrahydroxybutyl
	 * In the Fischer projection the atom the chain is attached to is at the top.
	 * @param stereoChemistryEl
	 * @throws StructureBuildingException
	 */
	private void assignConfigurationalPrefixToPolyhydroxyalkyl(Element stereoChemistryEl) throws StructureBuildingException {
		String unsupportedMessage = "Unable to apply " + stereoChemistryEl.getValue() + " as it does not precede a polyhydroxyalkyl substituent";
		Element chainEl = stereoChemistryEl.getParent().getName().equals(BRACKET_EL) ? stereoChemistryEl : stereoChemistryEl.getParent();
		do {//the chain is the last substituent in the same bracket
			if (chainEl.getName().equals(BRACKET_EL)) {
				chainEl = chainEl.getChild(0);
			}
			for (Element next = OpsinTools.getNextSibling(chainEl); next != null; next = OpsinTools.getNextSibling(next)) {
				if (!next.getName().equals(HYPHEN_EL)) {
					chainEl = next;
				}
			}
		} while (chainEl.getName().equals(BRACKET_EL));
		Element group = chainEl.getName().equals(SUBSTITUENT_EL) ? chainEl.getFirstChildElement(GROUP_EL) : null;
		if (group == null || !ALKANESTEM_SUBTYPE_VAL.equals(group.getAttributeValue(SUBTYPE_ATR))) {
			throw new StructureBuildingException(unsupportedMessage);
		}
		Fragment chain = group.getFrag();
		Set<Atom> substituentAtoms = new HashSet<>();//includes substituents of the chain
		for (Element groupInSubstituent : OpsinTools.getDescendantElementsWithTagName(chainEl.getParent(), GROUP_EL)) {
			substituentAtoms.addAll(groupInSubstituent.getFrag().getAtomList());
		}
		List<Atom> stereoCentres = new ArrayList<>();
		for (int i = 1; i <= chain.getChainLength(); i++) {
			Atom atom = chain.getAtomByLocantOrThrow(String.valueOf(i));
			if (notExplicitlyDefinedStereoCentreMap.containsKey(atom)) {
				stereoCentres.add(atom);
			}
		}
		String[] configurations = stereoChemistryEl.getAttributeValue(VALUE_ATR).split("/");
		if (stereoCentres.size() != configurations.length) {
			throw new StructureBuildingException("Disagreement between number of stereocentres on chain: " + stereoCentres.size() + " and centres defined by configurational prefix: " + configurations.length);
		}
		for (int i = 0; i < configurations.length; i++) {
			Atom stereoCentre = stereoCentres.get(i);
			int locant = Integer.parseInt(stereoCentre.getFirstLocant());
			Atom above = locant > 1 ? chain.getAtomByLocant(String.valueOf(locant - 1)) : null;
			Atom below = chain.getAtomByLocant(String.valueOf(locant + 1));
			Atom oxygen = null;
			boolean unexpectedNeighbour = false;
			for (Atom neighbour : stereoCentre.getAtomNeighbours()) {
				if (neighbour == above || neighbour == below || neighbour.getElement() == ChemEl.H) {
					continue;
				}
				if (locant == 1 && above == null && !substituentAtoms.contains(neighbour)) {
					above = neighbour;
				}
				else if (oxygen == null && neighbour.getElement() == ChemEl.O && substituentAtoms.contains(neighbour)) {
					oxygen = neighbour;
				}
				else {
					unexpectedNeighbour = true;
				}
			}
			if (above == null || below == null || oxygen == null || unexpectedNeighbour) {
				throw new StructureBuildingException(unsupportedMessage);
			}
			Atom hydrogen = null;
			for (Atom neighbour : stereoCentre.getAtomNeighbours()) {
				if (neighbour.getElement() == ChemEl.H) {
					hydrogen = neighbour;
				}
			}
			//if the oxygen is on the right: the hydrogen, oxygen and atom below are anticlockwise when viewed from the atom above
			Atom[] atomRefs4 = new Atom[] {above, hydrogen != null ? hydrogen : AtomParity.hydrogen, oxygen, below};
			if (configurations[i].equals("r")) {
				stereoCentre.setAtomParity(atomRefs4, -1);
			}
			else if (configurations[i].equals("l")) {
				stereoCentre.setAtomParity(atomRefs4, 1);
			}
			else {
				throw new StructureBuildingException("D or L is required to apply: " + stereoChemistryEl.getValue());
			}
			notExplicitlyDefinedStereoCentreMap.remove(stereoCentre);
		}
		stereoChemistryEl.detach();
	}
	
	private void assignDlStereochem(Element stereoChemistryEl) throws StructureBuildingException {
		String dOrL = stereoChemistryEl.getAttributeValue(VALUE_ATR);
		Element elementToApplyTo = OpsinTools.getNextSiblingIgnoringCertainElements(stereoChemistryEl, new String[]{STEREOCHEMISTRY_EL});
		if (elementToApplyTo != null
				&& elementToApplyTo.getName().equals(GROUP_EL)
				&& attemptAssignmentOfDlStereoToFragment(elementToApplyTo.getFrag(), dOrL)){
			// D/L adjacent to group that now has an appropriate stereocentre e.g. glycine
			return;
		}

		Element parentSubBracketOrRoot = stereoChemistryEl.getParent();
		//generally the LAST group in this list will be the appropriate group
		//we use the same algorithm as for unlocanted substitution so as to deprecate assignment into brackets
		List<Fragment> possibleFragments = StructureBuildingMethods.findAlternativeFragments(parentSubBracketOrRoot);
		List<Element> adjacentGroupEls = OpsinTools.getDescendantElementsWithTagName(parentSubBracketOrRoot, GROUP_EL);
		for (int i = adjacentGroupEls.size()-1; i >=0; i--) {
			possibleFragments.add(adjacentGroupEls.get(i).getFrag());
		}
		for (Fragment fragment : possibleFragments) {
			if (attemptAssignmentOfDlStereoToFragment(fragment, dOrL)) {
				return;
			}
		}
		throw new StereochemistryException("Could not find stereocentre to apply " + dOrL.toUpperCase(Locale.ROOT) + " stereochemistry to");
	}


	private boolean attemptAssignmentOfDlStereoToFragment(Fragment fragment, String dOrL) throws StereochemistryException, StructureBuildingException {
		List<Atom> atomList = fragment.getAtomList();
		for (Atom potentialStereoAtom : atomList) {
			if (notExplicitlyDefinedStereoCentreMap.containsKey(potentialStereoAtom) && potentialStereoAtom.getBondCount() == 4) {
				Atom acidGroup = null;//The carbon with the highest positive bond order sum to chalcogens
				Atom amineOrAlcohol = null;//N or O e.g. NH2 (as this may be substituted don't check H count)
				Atom sideChain = null;//A carbon
				Atom hydrogen = null;//A hydrogen
				int acidGroupScore = 0;
				int sideChainScore = 0;
				for (Atom atom : potentialStereoAtom.getAtomNeighbours()) {
					ChemEl el = atom.getElement();
					if (el == ChemEl.H) {
						hydrogen = atom;
					}
					else if (el == ChemEl.C) {
						int chalcogenBondOrderSum = 0;
						for (Bond bond : atom.getBonds()) {
							Atom neighbour2 = bond.getOtherAtom(atom);
							if (neighbour2 != potentialStereoAtom && neighbour2.getElement().isChalcogen()) {
								chalcogenBondOrderSum += bond.getOrder();
							}
						}
						if (chalcogenBondOrderSum > acidGroupScore) {
							if (acidGroup != null) {
								sideChain = acidGroup;
								sideChainScore = acidGroupScore;
							}
							acidGroup = atom;
							acidGroupScore = chalcogenBondOrderSum;
						} else {
							sideChain = atom;
							sideChainScore = chalcogenBondOrderSum;
						}
					}
					else if (el == ChemEl.O || el ==ChemEl.N) {
						amineOrAlcohol = atom;
					}
				}
				if (acidGroup != null && acidGroupScore > sideChainScore
						&& amineOrAlcohol != null && sideChain != null && hydrogen != null) {
					Atom[] atomRefs4 = new Atom[]{acidGroup, sideChain, amineOrAlcohol, hydrogen};
					if (dOrL.equals("l") || dOrL.equals("ls")) {
						potentialStereoAtom.setAtomParity(atomRefs4, -1);
					} else if (dOrL.equals("d") || dOrL.equals("ds")) {
						potentialStereoAtom.setAtomParity(atomRefs4, 1);
					} else if (dOrL.equals("dl")) {
						potentialStereoAtom.setAtomParity(atomRefs4, 1);
						potentialStereoAtom.setStereoGroup(new StereoGroup(StereoGroupType.Rac,++state.numRacGrps));
					} else{
						throw new RuntimeException("OPSIN bug: Unexpected value for D/L stereochemistry found: " + dOrL );
					}
					notExplicitlyDefinedStereoCentreMap.remove(potentialStereoAtom);
					return true;
				}
			}
		}
		return false;
	}

	static int swapsRequiredToSort(Atom[] atomRefs4){
		Atom[] atomRefs4Copy = atomRefs4.clone();
		int swapsPerformed = 0;
		int i,j;
	
		for (i=atomRefs4Copy.length; --i >=0;) {
			boolean swapped = false;
			for (j=0; j<i;j++) {
				if (atomRefs4Copy[j].getID() > atomRefs4Copy[j+1].getID()){
					Atom temp = atomRefs4Copy[j+1];
					atomRefs4Copy[j+1] = atomRefs4Copy[j];
					atomRefs4Copy[j] = temp;
					swapsPerformed++;
					swapped = true;
				}
			}
			if (!swapped){
				return swapsPerformed;
			}
		}
		return swapsPerformed;
	}
	
	static boolean checkEquivalencyOfAtomsRefs4AndParity(Atom[] atomRefs1, int atomParity1, Atom[] atomRefs2, int atomParity2){
		int swaps1 = swapsRequiredToSort(atomRefs1);
		int swaps2 = swapsRequiredToSort(atomRefs2);
		if (atomParity1 < 0 && atomParity2 > 0 || atomParity1 > 0 && atomParity2 < 0){
			 swaps1++;
		}
		return swaps1 %2 == swaps2 %2;
	}
}

