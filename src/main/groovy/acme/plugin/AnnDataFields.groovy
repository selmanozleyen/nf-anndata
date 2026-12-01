package acme.plugin

import java.nio.file.Paths

import nictru.nf.anndata.AnnData
import org.yaml.snakeyaml.Yaml

/**
 * Declared AnnData fields for pipeline steps, checked when a task is created (before it is submitted).
 *
 * A channel item is [meta, base, outputs]: an AnnData base plus the output stores earlier steps wrote for it.
 * meta carries
 *   fields: fields available in base + outputs, as anndata accessor strings ("X", "obsm.pca", "obs.batch", ...)
 *   shapes: field -> shape; aligned dims symbolic ("n_obs", "n_vars"), other dims as numbers
 *   n_obs, n_vars: of the base; null once a step reindexes that axis
 * A module declares, in its meta.yml `anndata:` section, the params that name fields, the fields it reads and writes
 * (templated by those params: "${p}", "${p#*.}" for the key of a field-valued param), and whether it `reindexes` obs/var.
 * Exposed to Nextflow scripts by AnnDataExtension.
 */
class AnnDataFields {

    private static final String TEMPLATE = /\$\{(\w+)(#\*\.)?\}/
    private static final Map<String, List<String>> ALIGNED = [
        X: ['n_obs', 'n_vars'], layers: ['n_obs', 'n_vars'], obsm: ['n_obs'], varm: ['n_vars'],
        obsp: ['n_obs', 'n_obs'], varp: ['n_vars', 'n_vars'],
    ]

    /** The meta entries of a base: fields, shapes, n_obs, n_vars. Use as `meta + anndataMeta(anndata(path))`. */
    static Map anndataMeta(AnnData ad) {
        List<String> fields = ad.fields
        Map shapes = fields.findAll { f -> ALIGNED.containsKey(slot(f)) }.collectEntries { f ->
            List<Integer> shape = ad.getShape(f)
            [f, shape == null ? null : shape.withIndex().collect { d, i -> i < ALIGNED[slot(f)].size() ? ALIGNED[slot(f)][i] : d }]
        }.findAll { k, v -> v != null }
        return [fields: fields, shapes: shapes, n_obs: ad.n_obs, n_vars: ad.n_vars]
    }

    /** A module's declaration (its meta.yml), resolved with its params; every declared param must be given. */
    static Map declaration(Object metaYml, Map args) {
        Map meta = (Map) new Yaml().load(Paths.get(metaYml.toString()).text)
        Map a = (Map) meta.anndata
        Set declared = ((a.params ?: []) as List) as Set
        Set given = args.keySet()
        if (given - declared) fail("${meta.name}: params ${given - declared} not declared under anndata.params")
        if (declared - given) fail("${meta.name}: params must be explicit, missing ${declared - given}")
        List reindexes = a.reindexes instanceof String ? [a.reindexes] : ((a.reindexes ?: []) as List)
        return [name: meta.name, reads: entries((Map) a.reads, args), writes: entries((Map) a.writes, args), reindexes: reindexes]
    }

    /** Before submission: every read is available and no write overwrites an existing field. */
    static void checkFields(Map meta, String process, Map decl) {
        List fields = (List) meta.fields
        def missing = ((Map) decl.reads).keySet().findAll { !(it in fields) }
        if (missing) fail("${process} on '${meta.id}' reads ${missing}, which no upstream step provides.\n  available: ${fields}")
        def clash = ((Map) decl.writes).keySet().findAll { it in fields }
        if (clash) fail("${process} on '${meta.id}' would overwrite ${clash}")
    }

    /** meta after a step: its writes (and their declared shapes) added; n_obs/n_vars unknown after it reindexes them. */
    static Map withWrites(Map meta, Map decl) {
        Map writes = (Map) decl.writes
        Map shapes = ((Map) meta.shapes ?: [:]) + writes.findAll { k, v -> ((Map) v)?.shape }.collectEntries { k, v -> [k, ((Map) v).shape] }
        Map out = meta + [fields: (((List) meta.fields) + writes.keySet()).unique().sort(), shapes: shapes]
        ((List) decl.reindexes).each { axis -> out["n_${axis}".toString()] = null }
        return out
    }

    /** Before concatenating along obs: same n_vars everywhere, same shape for every field that is concatenated. */
    static void checkConcat(List metas) {
        def nVars = metas.collect { ((Map) it).n_vars }.findAll { it != null }.unique()
        if (nVars.size() > 1) fail("concat: samples differ in n_vars ${metas.collectEntries { [((Map) it).id, ((Map) it).n_vars] }}; only aligned var can be concatenated")
        concatFields(metas).findAll { String f -> !f.startsWith('obs.') && !f.startsWith('var.') }.each { String f ->
            def shapes = metas.collect { (((Map) it).shapes as Map)?.get(f) }.findAll { it != null }.unique()
            if (shapes.size() > 1) fail("concat: ${f} differs in shape between samples: ${metas.collectEntries { [((Map) it).id, (((Map) it).shapes as Map)?.get(f)] }}")
        }
    }

    /** meta of an obs-concatenation: X/layers/obs/obsm common to all samples + var of the first; n_obs summed. */
    static Map concatMeta(List metas, String id = 'concat') {
        Map first = (Map) metas[0]
        def fields = concatFields(metas)
        def nObs = metas.every { ((Map) it).n_obs != null } ? metas.sum { ((Map) it).n_obs } : null
        return [id: id, fields: fields, shapes: ((Map) first.shapes ?: [:]).subMap(fields), n_obs: nObs, n_vars: first.n_vars]
    }

    private static List concatFields(List metas) {
        List firstFields = (List) ((Map) metas[0]).fields
        def common = firstFields.findAll { f -> metas.every { f in (List) ((Map) it).fields } }
        def kept = common.findAll { String f -> f == 'X' || ['layers.', 'obs.', 'obsm.'].any { f.startsWith(it) } }
        return (kept + firstFields.findAll { String f -> f.startsWith('var.') }).unique().sort()
    }

    private static String slot(String field) { field.tokenize('.')[0] }

    private static Map entries(Map m, Map p) {  // resolved field -> spec; dropped if its `when` param or a referenced param is null
        (m ?: [:]).findAll { k, v -> !((Map) v)?.when || p[((Map) v).when] != null }
            .collectEntries { k, v -> [resolve((String) k, p), resolveShape((Map) v ?: [:], p)] }.findAll { k, v -> k } as Map
    }

    private static Map resolveShape(Map spec, Map p) {  // shape: [n_obs, "${n_comps}"] -> [n_obs, 30]
        if (!spec.shape) return spec
        spec + [shape: ((List) spec.shape).collect { d -> d instanceof String && d.contains('$') ? resolve(d, p) as Integer : d }]
    }

    private static String resolve(String s, Map p) {  // ${p} (null if p is null), ${p#*.} (the key of a field-valued p)
        if ((s =~ TEMPLATE).collect { ((List) it)[1] }.any { p[it] == null }) return null
        s.replaceAll(TEMPLATE) { all, name, strip -> strip ? p[name].toString().tokenize('.').drop(1).join('.') : p[name].toString() }
    }

    private static void fail(String msg) { throw new IllegalArgumentException(msg) }
}
