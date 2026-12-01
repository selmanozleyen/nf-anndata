package acme.plugin

import java.nio.file.Path

import nictru.nf.anndata.AnnData
import org.yaml.snakeyaml.Yaml

/**
 * Declared AnnData fields for pipeline steps (see README, "Declared fields for pipeline steps").
 * Field ids are anndata.acc JSON lists: [obsm, pca], [layers, null] for X.
 */
class AnnDataFields {

    static final List X = ['layers', null]
    private static final String TEMPLATE = /\$\{(\w+)(?:\[(\d+)\])?\}/
    private static final List<String> SLOTS = ['obs', 'var', 'obsm', 'varm', 'obsp', 'varp', 'layers', 'uns']
    private static final Map<String, List<String>> ALIGNED = [
        layers: ['n_obs', 'n_vars'], obsm: ['n_obs'], varm: ['n_vars'], obsp: ['n_obs', 'n_obs'], varp: ['n_vars', 'n_vars'],
    ]

    /** meta of a base: fields, shapes (only those with a non-aligned dim, e.g. obsm columns), n_vars. */
    static Map anndataMeta(AnnData ad) {
        List fields = ad.fields
        Map shapes = fields.findAll { List f -> ALIGNED.containsKey(f[0]) }.collectEntries { List f ->
            [f, ad.getShape(f)?.withIndex()?.collect { d, i -> i < ALIGNED[f[0]].size() ? ALIGNED[f[0]][i] : d }]
        }.findAll { k, v -> informative((List) v) }
        return [fields: fields, shapes: shapes, n_vars: ad.n_vars]
    }

    /** The `anndata:` section of <moduleDir>/meta.yml resolved with args (every declared param given, no others). */
    static Map declaration(Path moduleDir, Map args) {
        declaration((Map) new Yaml().load(moduleDir.resolve('meta.yml').text), args)
    }

    static Map declaration(Map meta, Map args) {
        Map a = (Map) meta.anndata
        Set declared = ((a.params ?: []) as List) as Set
        if (args.keySet() - declared) fail("${meta.name}: params ${args.keySet() - declared} not declared under anndata.params")
        if (declared - args.keySet()) fail("${meta.name}: params must be explicit, missing ${declared - args.keySet()}")
        List entries = ((List) a.reads ?: []) + ((List) a.writes ?: [])
        List fieldParams = entries.collect { ((Map) it).field }.findAll { it instanceof String && it ==~ ('^' + TEMPLATE + '$') && !((String) it).contains('[') }
            .collect { ((String) it)[2..-2] }.unique()
        return [name: meta.name, params: args, field_params: fieldParams,
                reads: resolve((List) a.reads, args).collect { it.field }, writes: resolve((List) a.writes, args)]
    }

    /**
     * Before submission: every read is available and no write overwrites a field. Returns meta with the step's
     * writes (and their declared shapes) added.
     */
    static Map withWrites(Map meta, Map decl) {
        List fields = (List) meta.fields
        def missing = ((List) decl.reads).findAll { !(it in fields) }
        if (missing) fail("${decl.name} on '${meta.id}' reads ${missing}, which no upstream step provides.\n  available: ${fields}")
        List writes = (List) decl.writes
        def clash = writes*.field.findAll { it in fields }
        if (clash) fail("${decl.name} on '${meta.id}' would overwrite ${clash}")
        Map shapes = ((Map) meta.shapes ?: [:]) + writes.findAll { informative((List) it.shape) }.collectEntries { [it.field, it.shape] }
        return meta + [fields: (fields + writes*.field).unique().sort { it.toString() }, shapes: shapes]
    }

    private static boolean informative(List shape) { shape?.any { it instanceof Number } }

    // [{field, shape?, when?}] -> [{field, shape?}]. An entry is dropped when its `when` param, or a param its field
    // names, is null; a shape dim naming a null param is null (unknown).
    private static List resolve(List entries, Map p) {
        (entries ?: []).findAll { Map e ->
            if (e.when != null) param(p, (String) e.when, "when: ${e.when}")
            (e.when == null || p[e.when] != null) && names(e.field).every { param(p, it, "field ${e.field}") != null }
        }.collect { Map e ->
            Map r = [field: field(sub(e.field, p, "field ${e.field}"))]
            if (e.shape) r.shape = ((List) e.shape).collect { d -> names(d).every { param(p, it, "shape ${e.shape}") != null } ? sub(d, p, "shape ${e.shape}") : null }
            r
        }
    }

    private static List<String> names(Object v) {  // params a template value names
        v instanceof List ? ((List) v).collectMany { names(it) } : v instanceof String ? ((String) v).findAll(TEMPLATE) { all, n, i -> n } : []
    }

    private static Object sub(Object v, Map p, String where) {  // fill templates; ${p} whole -> p's value
        if (v instanceof List) return ((List) v).collect { sub(it, p, where) }
        if (!(v instanceof String) || !((String) v).contains('${')) return v
        String s = (String) v
        def whole = s =~ ('^' + TEMPLATE + '$')
        if (whole.matches()) return value(p, whole.group(1), whole.group(2), where)
        return s.replaceAll(TEMPLATE) { all, n, i ->
            def x = value(p, (String) n, (String) i, where)
            if (!(x instanceof CharSequence || x instanceof Integer || x instanceof Long)) fail("${where}: can't put ${n} = ${x} inside a string")
            x.toString()
        }
    }

    private static Object value(Map p, String n, String i, String where) {
        def x = param(p, n, where)
        if (i == null) return x instanceof CharSequence ? x.toString() : x
        if (!(x instanceof List) || (i as int) >= ((List) x).size()) fail("${where}: ${n} = ${x} has no element ${i}")
        return ((List) x)[i as int]
    }

    private static Object param(Map p, String n, String where) {
        if (!p.containsKey(n)) fail("${where}: ${n} is not a declared param")
        return p[n]
    }

    private static List field(Object f) {  // [slot, key], or [layers, null] for X
        if (!(f instanceof List && (f == X || (f.size() == 2 && f[0] in SLOTS && f[1] instanceof String))))
            fail("${f} is not a whole field: [slot, key] with a string key, or [layers, null] for X")
        return new ArrayList((List) f)
    }

    private static void fail(String msg) { throw new IllegalArgumentException(msg) }
}
