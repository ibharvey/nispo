package uk.ac.cam.ch.wwmm.opsin;

import java.io.*;
import java.lang.reflect.Field;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Prints, for each name on standard input, the structure OPSIN reads and the atoms of each parent (root) in it. */
public class ParentReader {
  static Object field(Object o, String name) throws Exception {
    Field f = NameToStructure.class.getDeclaredField(name); f.setAccessible(true); return f.get(o);
  }
  static void groups(Element e, List<Element> out) {
    if (e.getName().equals("group")) { out.add(e); return; }
    for (int i = 0; i < e.getChildCount(); i++) groups(e.getChild(i), out);
  }
  static void roots(Element e, List<Element> out) {
    if (e.getName().equals("root")) { groups(e, out); return; }
    for (int i = 0; i < e.getChildCount(); i++) roots(e.getChild(i), out);
  }
  static String read(NameToStructure n2s, String name) throws Exception {
    NameToStructureConfig config = new NameToStructureConfig();
    List<Element> parses = ((Parser) field(n2s, "parser")).parse(config, PreProcessor.preProcess(name));
    Collections.sort(parses, new SortParses());
    for (Element parse : parses) {
      try {
        BuildState state = new BuildState(config);
        new ComponentGenerator(state).processParse(parse);
        new ComponentProcessor(state, new SuffixApplier(state, (SuffixRules) field(n2s, "suffixRules"))).processParse(parse);
        List<Element> before = new ArrayList<>(); roots(parse, before);
        Map<Fragment, Integer> size = new IdentityHashMap<>(); Map<String, Integer> byValue = new HashMap<>();
        for (Element g : before) if (g.getFrag() != null) {
          int n = g.getFrag().getAtomList().size(); size.put(g.getFrag(), n); byValue.put(g.getValue(), n);
        }
        Fragment whole = new StructureBuilder(state).buildFragment(parse);
        List<Element> after = new ArrayList<>(); roots(parse, after);
        Map<Atom, Integer> index = new IdentityHashMap<>(); StringBuilder out = new StringBuilder();
        for (Atom a : whole.getAtomList()) {
          if (a.getElement() == ChemEl.H && a.getBonds().size() == 1 && a.getIsotope() == null) continue;
          if (index.size() > 0) out.append(','); index.put(a, index.size());
          out.append(a.getElement()).append(':').append(a.getCharge());
        }
        out.append('\t'); boolean first = true;
        for (Bond b : whole.getBondSet()) {
          Integer x = index.get(b.getFromAtom()), y = index.get(b.getToAtom());
          if (x == null || y == null) continue;
          if (!first) out.append(','); first = false; out.append(x).append('-').append(y).append('-').append(b.getOrder());
        }
        out.append('\t'); first = true;
        for (Element g : after) {
          if (g.getFrag() == null) continue;
          Integer n = size.get(g.getFrag()); if (n == null) n = byValue.get(g.getValue()); if (n == null) continue;
          if (!first) out.append(';'); first = false;
          StringBuilder one = new StringBuilder(); int k = 0;
          for (Atom a : g.getFrag().getAtomList()) {
            if (k++ >= n) break; Integer i = index.get(a); if (i != null) { if (one.length() > 0) one.append(' '); one.append(i); }
          }
          out.append(one);
        }
        return out.toString();
      } catch (Exception e) { /* the next reading */ }
    }
    return "";
  }
  public static void main(String[] args) throws Exception {
    NameToStructure n2s = NameToStructure.getInstance();
    PrintStream out = new PrintStream(System.out, true, "UTF-8");
    BufferedReader in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.UTF_8)); String line;
    while ((line = in.readLine()) != null) { String r; try { r = read(n2s, line); } catch (Exception e) { r = ""; } out.println(r); }
  }
}
