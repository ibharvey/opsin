package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayList;
import java.util.List;

import static uk.ac.cam.ch.wwmm.opsin.XmlDeclarations.*;

/**
 * Writes out the multiplied components of polycyclic spiro systems (P-24.7) such that each component is preceded by its own spiro locant e.g.
 * trispiro[X-2,2':4,2'':6,2'''-tris(Y)] --> trispiro[X-2,2'-Y-4,2''-Y-6,2'''-Y]
 */
class PolycyclicSpiroExpander {

	private PolycyclicSpiroExpander() {
	}

	/**
	 * Removes the brackets around components that are not multiplied e.g. spiro[X-2,2'-[Y]] --> spiro[X-2,2'-Y]
	 * @param subOrRoot
	 * @throws ComponentGenerationException
	 */
	static void removeRedundantBrackets(Element subOrRoot) throws ComponentGenerationException {
		if (subOrRoot.getChildElements(POLYCYCLICSPIRO_EL).isEmpty()) {
			return;
		}
		if (subOrRoot.getChildElements(STRUCTURALOPENBRACKET_EL).size() != subOrRoot.getChildElements(STRUCTURALCLOSEBRACKET_EL).size()) {
			throw new ComponentGenerationException("Mismatched brackets in polycyclic spiro system");
		}
		for (Element openBracket : subOrRoot.getChildElements(STRUCTURALOPENBRACKET_EL)) {
			Element previous = OpsinTools.getPreviousSibling(openBracket);
			if (previous != null && (previous.getName().equals(SPIROLOCANT_EL) || previous.getName().equals(COLONORSEMICOLONDELIMITEDLOCANT_EL))) {
				Element closeBracket = OpsinTools.getNextSibling(openBracket, STRUCTURALCLOSEBRACKET_EL);
				if (closeBracket == null) {
					throw new ComponentGenerationException("Mismatched brackets in polycyclic spiro system");
				}
				openBracket.detach();
				closeBracket.detach();
			}
		}
	}

	/**
	 * @param state
	 * @param openBracket The bracket after the spiro descriptor
	 * @throws ComponentGenerationException
	 * @throws StructureBuildingException
	 */
	static void expandMultipliedComponents(BuildState state, Element openBracket) throws ComponentGenerationException, StructureBuildingException {
		Element innerBracket = findInnerBracket(openBracket);
		if (innerBracket == null) {
			checkAllLocantsArePairs(openBracket);
			return;
		}
		Element originalLastGroup = findLastGroup(openBracket);
		while (innerBracket != null) {
			Element multiplier = OpsinTools.getPreviousSibling(innerBracket);
			if (multiplier == null || !multiplier.getName().equals(MULTIPLIER_EL)) {
				throw new ComponentGenerationException("Unexpected bracket in polycyclic spiro system");
			}
			List<Element> component = OpsinTools.getSiblingsUpToElementWithTagName(innerBracket, STRUCTURALCLOSEBRACKET_EL);
			for (Element element : component) {
				if (element.getName().equals(SPIROLOCANT_EL) || element.getName().equals(COLONORSEMICOLONDELIMITEDLOCANT_EL)) {
					throw new ComponentGenerationException("Mismatched brackets in polycyclic spiro system");
				}
			}
			Element closeBracket = OpsinTools.getNextSibling(component.get(component.size() - 1));
			if (OpsinTools.getPreviousSibling(multiplier) == openBracket) {
				expandFirstComponent(state, component, multiplier, closeBracket);
			}
			else {
				expandLaterComponent(state, component, multiplier);
			}
			multiplier.detach();
			innerBracket.detach();
			closeBracket.detach();
			innerBracket = findInnerBracket(openBracket);
		}
		checkAllLocantsArePairs(openBracket);
		Element lastGroup = findLastGroup(openBracket);
		if (lastGroup != originalLastGroup) {//any suffixes are for the whole spiro system, which is subsequently represented by its last group
			List<Fragment> suffixes = state.xmlSuffixMap.get(originalLastGroup);
			state.xmlSuffixMap.put(originalLastGroup, state.xmlSuffixMap.get(lastGroup));
			state.xmlSuffixMap.put(lastGroup, suffixes);
		}
	}

	private static Element findLastGroup(Element openBracket) {
		Element lastGroup = null;
		Element next = OpsinTools.getNextSibling(openBracket);
		while (next != null) {
			if (next.getName().equals(GROUP_EL)) {
				lastGroup = next;
			}
			next = OpsinTools.getNextSibling(next);
		}
		return lastGroup;
	}

	private static void checkAllLocantsArePairs(Element openBracket) throws ComponentGenerationException {
		Element next = OpsinTools.getNextSibling(openBracket);
		while (next != null && !next.getName().equals(STRUCTURALCLOSEBRACKET_EL)) {
			if (next.getName().equals(COLONORSEMICOLONDELIMITEDLOCANT_EL)) {
				throw new ComponentGenerationException("Multiplied component expected for locants: " + next.getValue());
			}
			next = OpsinTools.getNextSibling(next);
		}
	}

	private static Element findInnerBracket(Element openBracket) {
		Element next = OpsinTools.getNextSibling(openBracket);
		while (next != null && !next.getName().equals(STRUCTURALCLOSEBRACKET_EL)) {
			if (next.getName().equals(STRUCTURALOPENBRACKET_EL)) {
				return next;
			}
			next = OpsinTools.getNextSibling(next);
		}
		return null;
	}

	/**
	 * e.g. X-2,2':4,2''-bis(Y)
	 */
	private static void expandLaterComponent(BuildState state, List<Element> component, Element multiplier) throws ComponentGenerationException, StructureBuildingException {
		String[][] locantPairs = getLocantPairs(OpsinTools.getPreviousSibling(multiplier), multiplier);
		Element previous = component.get(component.size() - 1);
		for (int i = 1; i < locantPairs.length; i++) {
			previous = insertAfter(previous, createSpiroLocant(locantPairs[i][0], locantPairs[i][1], null));
			previous = insertCopyAfter(state, previous, component);
		}
		Element locantEl = OpsinTools.getPreviousSibling(multiplier);
		OpsinTools.insertBefore(locantEl, createSpiroLocant(locantPairs[0][0], locantPairs[0][1], null));
		locantEl.detach();
	}

	/**
	 * bis(X)-2,2'':2',2''-Y (primes in the order in which the components are cited) or
	 * bis(X)-1,2':6',1''-Y (primes in the order in which the components are connected)
	 * In both cases all pairs of locants have the locant of Y in common
	 */
	private static void expandFirstComponent(BuildState state, List<Element> component, Element multiplier, Element closeBracket) throws ComponentGenerationException, StructureBuildingException {
		Element locantEl = OpsinTools.getNextSibling(closeBracket);
		String[][] locantPairs = getLocantPairs(locantEl, multiplier);
		int primesOfNextComponent = findCommonNumberOfPrimes(locantPairs);

		Element endOfNextComponent = locantEl;
		Element next = OpsinTools.getNextSibling(locantEl);
		while (!next.getName().equals(SPIROLOCANT_EL) && !next.getName().equals(COLONORSEMICOLONDELIMITEDLOCANT_EL) && !next.getName().equals(STRUCTURALCLOSEBRACKET_EL)) {
			endOfNextComponent = next;
			next = OpsinTools.getNextSibling(next);
		}
		Element previous = endOfNextComponent;
		for (int i = 0; i < locantPairs.length; i++) {
			boolean nextComponentIsFirst = StringTools.countTerminalPrimes(locantPairs[i][0]) == primesOfNextComponent;
			String locantOfNextComponent = locantPairs[i][nextComponentIsFirst ? 0 : 1];
			String locant = locantPairs[i][nextComponentIsFirst ? 1 : 0];
			int primes = StringTools.countTerminalPrimes(locant);
			if (i == 0) {
				if (primes != 0) {
					throw new ComponentGenerationException("Unprimed locant expected for the first component of polycyclic spiro system");
				}
				OpsinTools.insertBefore(locantEl, createSpiroLocant(locant, locantOfNextComponent, primesOfNextComponent));
			}
			else {
				previous = insertAfter(previous, createSpiroLocant(locantOfNextComponent, locant, primes));
				previous = insertCopyAfter(state, previous, component);
			}
		}
		locantEl.detach();
	}

	private static int findCommonNumberOfPrimes(String[][] locantPairs) throws ComponentGenerationException {
		int common = -1;
		for (String candidate : locantPairs[0]) {
			int primes = StringTools.countTerminalPrimes(candidate);
			boolean inAllPairs = true;
			for (String[] locantPair : locantPairs) {
				inAllPairs &= (StringTools.countTerminalPrimes(locantPair[0]) == primes) != (StringTools.countTerminalPrimes(locantPair[1]) == primes);
			}
			if (inAllPairs) {
				if (common != -1) {
					throw new ComponentGenerationException("Unable to determine which locants of polycyclic spiro system refer to which component");
				}
				common = primes;
			}
		}
		if (common == -1) {
			throw new ComponentGenerationException("Unable to determine which locants of polycyclic spiro system refer to which component");
		}
		return common;
	}

	private static String[][] getLocantPairs(Element locantEl, Element multiplier) throws ComponentGenerationException {
		if (locantEl == null || !locantEl.getName().equals(COLONORSEMICOLONDELIMITEDLOCANT_EL)) {
			throw new ComponentGenerationException("Pairs of locants expected for multiplied component of polycyclic spiro system");
		}
		String[] pairs = StringTools.removeDashIfPresent(locantEl.getValue()).split("[:;]");
		if (pairs.length != Integer.parseInt(multiplier.getAttributeValue(VALUE_ATR))) {
			throw new ComponentGenerationException("Mismatch between number of locants and multiplier in polycyclic spiro system: " + locantEl.getValue());
		}
		String[][] locantPairs = new String[pairs.length][];
		for (int i = 0; i < pairs.length; i++) {
			locantPairs[i] = pairs[i].split(",");
			if (locantPairs[i].length != 2) {
				throw new ComponentGenerationException("Incorrect number of locants found before component of polycyclic spiro system");
			}
		}
		return locantPairs;
	}

	/**
	 * @param locant1
	 * @param locant2
	 * @param primes The number of primes of the component after the locant. If null this is the number of components before it
	 * @return
	 */
	private static Element createSpiroLocant(String locant1, String locant2, Integer primes) {
		Element spiroLocant = new TokenEl(SPIROLOCANT_EL, locant1 + "," + locant2);
		if (primes != null) {
			spiroLocant.addAttribute(new Attribute(VALUE_ATR, primes.toString()));
		}
		return spiroLocant;
	}

	private static Element insertAfter(Element previous, Element newElement) {
		OpsinTools.insertAfter(previous, newElement);
		return newElement;
	}

	private static Element insertCopyAfter(BuildState state, Element previous, List<Element> component) throws StructureBuildingException {
		for (Element element : component) {
			Element copy = element.copy();
			if (element.getFrag() != null) {
				Fragment frag = state.fragManager.copyFragment(element.getFrag());
				copy.setFrag(frag);
				frag.setTokenEl(copy);
				state.xmlSuffixMap.put(copy, new ArrayList<Fragment>());
			}
			previous = insertAfter(previous, copy);
		}
		return previous;
	}
}
