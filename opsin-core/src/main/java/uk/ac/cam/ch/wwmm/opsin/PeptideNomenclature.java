package uk.ac.cam.ch.wwmm.opsin;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Expands the trivial name of a peptide with a known sequence into the equivalent systematic name (IUPAC 2013 P-103.3)
 * e.g. bradykinin is L-arginyl-L-prolyl-L-prolylglycyl-L-phenylalanyl-L-seryl-L-prolyl-L-phenylalanyl-L-arginine
 *
 * Residues may be added at either end (P-103.3.5.2) e.g. valylbradykinin, bradykininylleucine,
 * replaced (P-103.3.5.1) e.g. [3-D-proline]bradykinin, inserted (P-103.3.5.3) e.g. endo-6a-alanine-bradykinin
 * or removed (P-103.3.5.4) e.g. des-8-phenylalanine-bradykinin.
 * Additions are simply the peptide's name used as part of a systematic peptide name, whilst the other operations
 * are applied to the stored sequence before the systematic name is formed.
 */
class PeptideNomenclature {

	/**The sequences, from the amino end, of the peptides that may be named trivially*/
	private static final Map<String, String[]> NAME_TO_SEQUENCE = new LinkedHashMap<>();

	/**The acyl group corresponding to each amino acid that may be cited as a residue*/
	private static final Map<String, String> ACID_TO_ACYL = new LinkedHashMap<>();

	private static final String RESIDUE_REGEX = "((?:[dl]-)?[a-z]{3,})";
	private static final Pattern MATCH_REPLACEMENT = Pattern.compile("\\[([1-9][0-9]*)-" + RESIDUE_REGEX + "\\]-?$");
	private static final Pattern MATCH_INSERTION = Pattern.compile("endo-([1-9][0-9]*)a-" + RESIDUE_REGEX + "-$");
	private static final Pattern MATCH_DELETION = Pattern.compile("des-([1-9][0-9]*)-" + RESIDUE_REGEX + "-$");

	static {
		NAME_TO_SEQUENCE.put("bradykinin", new String[]{"l-arginine", "l-proline", "l-proline", "glycine",
				"l-phenylalanine", "l-serine", "l-proline", "l-phenylalanine", "l-arginine"});
		NAME_TO_SEQUENCE.put("kallidin", new String[]{"l-lysine", "l-arginine", "l-proline", "l-proline", "glycine",
				"l-phenylalanine", "l-serine", "l-proline", "l-phenylalanine", "l-arginine"});
		NAME_TO_SEQUENCE.put("angiotensin ii", new String[]{"l-aspartic acid", "l-arginine", "l-valine", "l-tyrosine",
				"l-isoleucine", "l-histidine", "l-proline", "l-phenylalanine"});

		ACID_TO_ACYL.put("alanine", "alanyl");
		ACID_TO_ACYL.put("arginine", "arginyl");
		ACID_TO_ACYL.put("asparagine", "asparaginyl");
		ACID_TO_ACYL.put("aspartic acid", "alpha-aspartyl");
		ACID_TO_ACYL.put("cysteine", "cysteinyl");
		ACID_TO_ACYL.put("glutamine", "glutaminyl");
		ACID_TO_ACYL.put("glycine", "glycyl");
		ACID_TO_ACYL.put("histidine", "histidyl");
		ACID_TO_ACYL.put("isoleucine", "isoleucyl");
		ACID_TO_ACYL.put("leucine", "leucyl");
		ACID_TO_ACYL.put("lysine", "lysyl");
		ACID_TO_ACYL.put("methionine", "methionyl");
		ACID_TO_ACYL.put("phenylalanine", "phenylalanyl");
		ACID_TO_ACYL.put("proline", "prolyl");
		ACID_TO_ACYL.put("serine", "seryl");
		ACID_TO_ACYL.put("threonine", "threonyl");
		ACID_TO_ACYL.put("tryptophan", "tryptophyl");
		ACID_TO_ACYL.put("tyrosine", "tyrosyl");
		ACID_TO_ACYL.put("valine", "valyl");
	}

	/**
	 * Replaces the name of a peptide, and any prefixes that modify its sequence, with the systematic name of the peptide
	 * @param name
	 * @return the name, unchanged if it does not contain the name of a peptide with a known sequence
	 */
	static String expandPeptideNames(String name) {
		String lowerCasedName = StringTools.lowerCaseAsciiString(name);
		for (Map.Entry<String, String[]> peptide : NAME_TO_SEQUENCE.entrySet()) {
			int start = lowerCasedName.indexOf(peptide.getKey());
			if (start < 0) {
				continue;
			}
			int end = start + peptide.getKey().length();
			boolean isAcyl = lowerCasedName.startsWith("yl", end);//e.g. bradykininylleucine
			if (isAcyl) {
				end += 2;
			}
			else if (end < name.length() && Character.isLetter(name.charAt(end))) {
				continue;//part of a longer word e.g. angiotensin III
			}
			List<String> residues = new ArrayList<>(Arrays.asList(peptide.getValue()));
			int endOfRetainedPrefix = applySequenceModifications(lowerCasedName.substring(0, start), residues);
			if (endOfRetainedPrefix < 0) {
				return name;//the prefixes do not describe this peptide, so the name is left to be rejected
			}
			String sequenceName = formSystematicName(residues, isAcyl);
			if (sequenceName == null) {
				return name;
			}
			StringBuilder sb = new StringBuilder(name.substring(0, endOfRetainedPrefix));
			if (endsWithLetter(sb)) {
				sb.append('-');
			}
			sb.append(sequenceName);
			String followingName = name.substring(end);
			if (!followingName.isEmpty() && Character.isLetter(followingName.charAt(0))) {
				sb.append('-');
			}
			sb.append(followingName);
			return sb.toString();
		}
		return name;
	}

	/**
	 * Forms the systematic name of the given sequence of residues
	 * @param residues
	 * @param isAcyl Whether the peptide is an acyl substituent rather than an acid
	 * @return the name, or null if a residue is not a recognised amino acid
	 */
	private static String formSystematicName(List<String> residues, boolean isAcyl) {
		StringBuilder sb = new StringBuilder();
		for (int i = 0, last = residues.size() - 1; i <= last; i++) {
			if (i > 0) {
				sb.append('-');
			}
			if (i == last && !isAcyl) {
				sb.append(residues.get(i));
			}
			else {
				String acyl = acylFormOfResidue(residues.get(i));
				if (acyl == null) {
					return null;
				}
				sb.append(acyl);
			}
		}
		return sb.toString();
	}

	/**
	 * Applies the prefixes at the end of the name in front of the peptide that modify its sequence
	 * @param precedingName The lower cased name in front of the peptide
	 * @param residues Modified in place
	 * @return The length of the name that remains in front of the peptide, or -1 if a prefix was inapplicable
	 */
	private static int applySequenceModifications(String precedingName, List<String> residues) {
		while (true) {
			Matcher replacement = MATCH_REPLACEMENT.matcher(precedingName);
			Matcher insertion = MATCH_INSERTION.matcher(precedingName);
			Matcher deletion = MATCH_DELETION.matcher(precedingName);
			boolean isReplacement = replacement.find();
			boolean isInsertion = !isReplacement && insertion.find();
			boolean isDeletion = !isReplacement && !isInsertion && deletion.find();
			Matcher matcher = isReplacement ? replacement : isInsertion ? insertion : deletion;
			if (!(isReplacement || isInsertion || isDeletion)) {
				return precedingName.length();
			}
			int position = Integer.parseInt(matcher.group(1));
			String residue = matcher.group(2);
			if (ACID_TO_ACYL.get(removeConfigurationalPrefix(residue)) == null || position > residues.size()) {
				return -1;
			}
			if (isReplacement) {
				residues.set(position - 1, residue);
			}
			else if (isInsertion) {
				residues.add(position, residue);
			}
			else if (removeConfigurationalPrefix(residues.get(position - 1)).equals(removeConfigurationalPrefix(residue))) {
				residues.remove(position - 1);
			}
			else {
				return -1;//the amino acid named is not the residue at that position
			}
			precedingName = precedingName.substring(0, matcher.start());
		}
	}

	/**
	 * @param residue e.g. d-proline
	 * @return The corresponding acyl group e.g. d-prolyl, or null if the amino acid is not a recognised residue
	 */
	private static String acylFormOfResidue(String residue) {
		String aminoAcid = removeConfigurationalPrefix(residue);
		String acyl = ACID_TO_ACYL.get(aminoAcid);
		return acyl != null ? residue.substring(0, residue.length() - aminoAcid.length()) + acyl : null;
	}

	private static String removeConfigurationalPrefix(String residue) {
		return residue.startsWith("d-") || residue.startsWith("l-") ? residue.substring(2) : residue;
	}

	private static boolean endsWithLetter(CharSequence name) {
		return name.length() > 0 && Character.isLetter(name.charAt(name.length() - 1));
	}
}
