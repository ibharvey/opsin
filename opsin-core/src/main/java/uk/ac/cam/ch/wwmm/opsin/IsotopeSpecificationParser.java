package uk.ac.cam.ch.wwmm.opsin;

import java.util.Arrays;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

class IsotopeSpecificationParser {
	
	private static final Pattern matchBoughtonIsotope =Pattern.compile("(?:-([^,]+(?:,[^,]+)*))?-((\\d+)([A-Z][a-z]?)|d)(\\d+)?");
	private static final Pattern matchIupacIsotope =Pattern.compile("(?:([^,]+(?:,[^,]+)*)-)?(\\d+)([A-Z][a-z]?)(\\d+)?");
	private static final Pattern matchElementSymbolLocant =Pattern.compile("[A-Z][a-z]?'*\\d*'*|methyl");

	static class IsotopeSpecification {
		private final ChemEl chemEl;
		private final int isotope;
		private final int multiplier;
		private final String[] locants;
		private final boolean countGiven;
		
		IsotopeSpecification(ChemEl chemEl, int isotope, int multiplier, String[] locants, boolean countGiven) {
			this.chemEl = chemEl;
			this.isotope = isotope;
			this.multiplier = multiplier;
			this.locants = locants;
			this.countGiven = countGiven;
		}

		ChemEl getChemEl() {
			return chemEl;
		}

		int getIsotope() {
			return isotope;
		}

		int getMultiplier() {
			return multiplier;
		}

		String[] getLocants() {
			return locants;
		}

		/**
		 * Was the number of nuclides explicitly stated e.g. true for 2H1, false for 2H
		 * @return
		 */
		boolean isCountGiven() {
			return countGiven;
		}
	}
	
	static IsotopeSpecification parseIsotopeSpecification(Element isotopeSpecification) throws StructureBuildingException {
		String type = isotopeSpecification.getAttributeValue(XmlDeclarations.TYPE_ATR);
		if (XmlDeclarations.BOUGHTONSYSTEM_TYPE_VAL.equals(type)) {
			return processBoughtonIsotope(isotopeSpecification);
		}
		else if (XmlDeclarations.IUPACSYSTEM_TYPE_VAL.equals(type)) {
			return processIupacIsotope(isotopeSpecification);
		}
		else {
			throw new RuntimeException("Unsupported isotope specification syntax");
		}
	}

	private static IsotopeSpecification processBoughtonIsotope(Element isotopeSpecification) throws StructureBuildingException {
		String val = isotopeSpecification.getValue();
		Matcher m = matchBoughtonIsotope.matcher(val);
		if (!m.matches()) {
			throw new RuntimeException("Malformed isotope specification: " + val);
		}
		int isotope;
		ChemEl chemEl;
		if (m.group(2).equals("d")) {
			isotope = 2;
			chemEl = ChemEl.H;
		}
		else {
			isotope = Integer.parseInt(m.group(3));
			chemEl = ChemEl.valueOf(m.group(4));
		}

		int multiplier = 1;
		String multiplierStr = m.group(5);
		if (multiplierStr != null) {
			multiplier = Integer.parseInt(multiplierStr);
		}
		
		String locantsStr = m.group(1);
		String[] locants = null;
		if(locantsStr != null) {
			locants = expandElementSymbolLocant(locantsStr.split(","), chemEl, multiplier);
			if (multiplierStr == null) {
				multiplier = locants.length;
			}
			else if (locants.length != multiplier) {
				throw new StructureBuildingException("Mismatch between number of locants: " + locants.length + " and number of " + chemEl.toString() + " isotopes requested: " + multiplier);
			}
			for (int i = 0; i < locants.length; i++) {
				locants[i] = OpsinTools.fixLocantCapitalisation(locants[i]);
			}
		}
		return new IsotopeSpecification(chemEl, isotope, multiplier, locants, multiplierStr != null);
	}
	
	private static IsotopeSpecification processIupacIsotope(Element isotopeSpecification) throws StructureBuildingException {
		String val = isotopeSpecification.getValue();
		Matcher m = matchIupacIsotope.matcher(val);
		if (!m.matches()) {
			throw new RuntimeException("Malformed isotope specification: " + val);
		}
		
		int isotope = Integer.parseInt(m.group(2));
		ChemEl chemEl = ChemEl.valueOf(m.group(3));
		if (!isPlausibleMassNumber(chemEl, isotope)) {
			throw new StructureBuildingException(isotope + chemEl.toString() + " is not a nuclide" + (locantMayBeMissingHyphen(chemEl, isotope) ? ". Is a hyphen missing after the locant?" : ""));
		}

		int multiplier = 1;
		String multiplierStr = m.group(4);
		if (multiplierStr != null) {
			multiplier = Integer.parseInt(multiplierStr);
		}
		
		String locantsStr = m.group(1);
		String[] locants = null;
		if(locantsStr != null) {
			locants = expandElementSymbolLocant(locantsStr.split(","), chemEl, multiplier);
			if (multiplierStr == null) {
				multiplier = locants.length;
			}
			else if (locants.length != multiplier) {
				throw new StructureBuildingException("Mismatch between number of locants: " + locants.length + " and number of " + chemEl.toString() +" isotopes requested: " + multiplier);
			}
			for (int i = 0; i < locants.length; i++) {
				locants[i] = OpsinTools.fixLocantCapitalisation(locants[i]);
			}
		}
		return new IsotopeSpecification(chemEl, isotope, multiplier, locants, multiplierStr != null);
	}

	/**
	 * Nuclides have at least as many nucleons as protons and, even for the most neutron rich nuclides, far fewer than 3 per proton
	 * Rejects names where a locant has been run into the mass number e.g. (513C) rather than (5-13C)
	 * @param chemEl
	 * @param massNumber
	 * @return
	 */
	private static boolean isPlausibleMassNumber(ChemEl chemEl, int massNumber) {
		int atomicNumber = chemEl.ATOMIC_NUM;
		return massNumber >= atomicNumber && massNumber <= 3 * atomicNumber + 6;
	}

	private static boolean locantMayBeMissingHyphen(ChemEl chemEl, int massNumber) {
		return massNumber > 99 && isPlausibleMassNumber(chemEl, massNumber % 100);
	}

	/**
	 * Hydrogens on the same heteroatom are indicated by one element symbol locant e.g. N-2H2 (P-82.2.5)
	 * and likewise those of a methyl group e.g. methyl-2H3
	 * The locant is repeated to give one locant per hydrogen
	 * @param locants
	 * @param chemEl
	 * @param multiplier
	 * @return
	 */
	private static String[] expandElementSymbolLocant(String[] locants, ChemEl chemEl, int multiplier) {
		if (chemEl == ChemEl.H && locants.length == 1 && multiplier > 1 && matchElementSymbolLocant.matcher(locants[0]).matches()) {
			String[] expandedLocants = new String[multiplier];
			Arrays.fill(expandedLocants, locants[0]);
			return expandedLocants;
		}
		return locants;
	}
}
