package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static uk.ac.cam.ch.wwmm.opsin.XmlDeclarations.*;

/**
 * Rewrites fusion nomenclature that uses enclosing marks or cumulative primes into the simpler form understood by {@link FusedRingBuilder}
 */
class FusionNomenclatureExpander {

	private static final Pattern MATCH_FIRST_ORDER_FUSION = Pattern.compile("([^:;-]+)-([a-zA-Z']+)");

	private FusionNomenclatureExpander() {
	}

	/**
	 * Removes the enclosing marks around:
	 * a multiplied parent component e.g. benzo[1,2-c:3,4-c']bis([1,2,5]oxadiazole)
	 * a whole fused ring system e.g. (benzo[1,2:4,5]di[7]annulene)-2-carbonitrile
	 * a multiplied prefix that is itself a fused ring system (P-25.3.6.3), which is written out as many times as it is present
	 * e.g. bis(pyrimido[5',4':4,5]pyrrolo)[2,3-c:3',2'-e] --> pyrimido[5',4':4,5]pyrrolo[2,3-c]pyrimido[5',4':4,5]pyrrolo[3,2-e]
	 * @param state
	 * @param subOrRoot
	 * @throws StructureBuildingException
	 */
	static void expandEnclosedComponents(BuildState state, Element subOrRoot) throws StructureBuildingException {
		if (!subOrRoot.getChildElements(PHANELOCANTS_EL).isEmpty()) {
			return;
		}
		for (Element openBracket : subOrRoot.getChildElements(STRUCTURALOPENBRACKET_EL)) {
			List<Element> contents = getElementsUpToMatchingBracket(openBracket);
			if (contents == null || !isFusedRingOrSingleRing(contents)) {
				continue;
			}
			Element closeBracket = OpsinTools.getNextSibling(contents.get(contents.size() - 1));
			Element beforeBracket = OpsinTools.getPreviousSibling(openBracket);
			Element afterBracket = OpsinTools.getNextSibling(closeBracket);
			if (beforeBracket != null && beforeBracket.getName().equals(MULTIPLIER_EL)) {
				Element beforeMultiplier = OpsinTools.getPreviousSibling(beforeBracket);
				if (afterBracket != null && afterBracket.getName().equals(FUSION_EL)) {
					if (beforeMultiplier != null && beforeMultiplier.getName().equals(MULTIPLIER_EL)) {
						throw new StructureBuildingException("Unexpected multiplier: " + beforeMultiplier.getValue());
					}
					writeOutMultipliedComponent(state, contents, beforeBracket, afterBracket);
				}
				else if (beforeMultiplier == null || !beforeMultiplier.getName().equals(FUSION_EL)) {
					continue;//not fusion nomenclature e.g. spiro[bis(..
				}
			}
			else if (countGroups(contents) < 2 || (beforeBracket != null &&
					(beforeBracket.getName().equals(RINGASSEMBLYMULTIPLIER_EL) || beforeBracket.getName().equals(POLYCYCLICSPIRO_EL)))) {
				continue;
			}
			openBracket.detach();
			closeBracket.detach();
		}
	}

	private static List<Element> getElementsUpToMatchingBracket(Element openBracket) {
		List<Element> contents = new ArrayList<>();
		int depth = 0;
		Element next = OpsinTools.getNextSibling(openBracket);
		while (next != null) {
			if (next.getName().equals(STRUCTURALCLOSEBRACKET_EL)) {
				if (depth == 0) {
					return contents.isEmpty() ? null : contents;
				}
				depth--;
			}
			else if (next.getName().equals(STRUCTURALOPENBRACKET_EL)) {
				depth++;
			}
			contents.add(next);
			next = OpsinTools.getNextSibling(next);
		}
		return null;
	}

	private static boolean isFusedRingOrSingleRing(List<Element> elements) {
		for (Element element : elements) {
			String name = element.getName();
			if (name.equals(RINGASSEMBLYMULTIPLIER_EL) || name.equals(POLYCYCLICSPIRO_EL) || name.equals(SPIROLOCANT_EL)) {
				return false;
			}
		}
		return countGroups(elements) > 0;
	}

	private static int countGroups(List<Element> elements) {
		int count = 0;
		for (Element element : elements) {
			if (element.getName().equals(GROUP_EL)) {
				count++;
			}
		}
		return count;
	}

	private static void writeOutMultipliedComponent(BuildState state, List<Element> component, Element multiplierEl, Element fusion) throws StructureBuildingException {
		int multiplier = Integer.parseInt(multiplierEl.getAttributeValue(VALUE_ATR));
		String fusionText = fusion.getValue().substring(1, fusion.getValue().length() - 1);
		String[] fusionDescriptors = fusionText.split(":");
		if (fusionDescriptors.length != multiplier) {
			throw new StructureBuildingException("Disagreement between number of components and fusion descriptor: " + fusionText);
		}
		for (int i = 0; i < multiplier; i++) {
			Matcher m = MATCH_FIRST_ORDER_FUSION.matcher(fusionDescriptors[i]);
			if (!m.matches()) {
				throw new StructureBuildingException("Unsupported fusion descriptor for a multiplied component that is itself a fused ring system: " + fusionText);
			}
			String locants = m.group(1);
			fusionDescriptors[i] = "[" + removePrimes(locants, getCommonPrimes(locants)) + "-" + m.group(2) + "]";
		}
		List<Element> copies = new ArrayList<>();
		for (int i = 1; i < multiplier; i++) {
			for (Element element : component) {
				Element copy = element.copy();
				if (element.getFrag() != null) {
					Fragment frag = state.fragManager.copyFragment(element.getFrag());
					copy.setFrag(frag);
					frag.setTokenEl(copy);
				}
				copies.add(copy);
			}
			copies.add(new TokenEl(FUSION_EL, fusionDescriptors[i]));
		}
		fusion.setValue(fusionDescriptors[0]);
		Element previous = fusion;
		for (Element copy : copies) {
			OpsinTools.insertAfter(previous, copy);
			previous = copy;
		}
		multiplierEl.detach();
	}

	/**
	 * When several different prefixes are attached to the parent component their locants may be distinguished using primes (P-25.3.4.2.3.3)
	 * e.g. the second prefix of cyclopenta[4,5]oxepino[3,2-a]cyclopenta[5',6']oxepino[3',2'-c]phenazine
	 * This removes these primes such that the locants of each first order prefix are unprimed
	 * @param nameComponents group and fusion elements
	 * @throws StructureBuildingException
	 */
	static void removeCumulativePrimes(List<Element> nameComponents) throws StructureBuildingException {
		int primesToRemove = 0;
		for (int i = nameComponents.size() - 1; i >= 0; i--) {
			Element fusion = nameComponents.get(i);
			if (!fusion.getName().equals(FUSION_EL)) {
				continue;
			}
			Element possibleMultiplier = i > 0 ? OpsinTools.getPreviousSibling(nameComponents.get(i - 1)) : null;
			if (possibleMultiplier != null && possibleMultiplier.getName().equals(MULTIPLIER_EL)) {
				primesToRemove = 0;
				continue;
			}
			String text = fusion.getValue().substring(1, fusion.getValue().length() - 1);
			Matcher m = MATCH_FIRST_ORDER_FUSION.matcher(text);
			if (m.matches()) {
				primesToRemove = getCommonPrimes(m.group(1));
				if (primesToRemove > 0) {
					fusion.setValue("[" + removePrimes(m.group(1), primesToRemove) + "-" + m.group(2) + "]");
				}
			}
			else if (!Character.isDigit(text.charAt(0))) {//just letters
				primesToRemove = 0;
			}
			else if (primesToRemove > 0) {
				StringBuilder sb = new StringBuilder("[");
				for (String locants : text.split(":")) {
					if (sb.length() > 1) {
						sb.append(':');
					}
					sb.append(removePrimes(locants, primesToRemove));
				}
				sb.append(']');
				fusion.setValue(sb.toString());
			}
		}
	}

	/**
	 * The number of primes if this is the same for all of the locants, otherwise 0
	 */
	private static int getCommonPrimes(String commaSeparatedLocants) {
		int primes = -1;
		for (String locant : commaSeparatedLocants.split(",")) {
			int primesOfLocant = StringTools.countTerminalPrimes(locant);
			if (primes != -1 && primes != primesOfLocant) {
				return 0;
			}
			primes = primesOfLocant;
		}
		return primes;
	}

	private static String removePrimes(String commaSeparatedLocants, int primesToRemove) throws StructureBuildingException {
		String[] locants = commaSeparatedLocants.split(",");
		for (int i = 0; i < locants.length; i++) {
			if (StringTools.countTerminalPrimes(locants[i]) < primesToRemove) {
				throw new StructureBuildingException("Incorrect number of primes in fusion bracket: " + commaSeparatedLocants);
			}
			locants[i] = locants[i].substring(0, locants[i].length() - primesToRemove);
		}
		return StringTools.arrayToString(locants, ",");
	}
}
