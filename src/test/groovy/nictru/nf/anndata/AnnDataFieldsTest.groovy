package nictru.nf.anndata

import java.nio.file.Files

import acme.plugin.AnnDataExtension
import spock.lang.Shared
import spock.lang.Unroll

class AnnDataFieldsTest extends AnnDataTestBase {

    @Shared AnnDataExtension ext = new AnnDataExtension()

    // a pca-like module declaration
    static final String PCA_YML = '''
name: scanpy_pca
anndata:
  params: [n_comps, use, mask, out]
  reads:
    "${use}": {}
    "${mask}": {}
  writes:
    "${out}": {shape: [n_obs, "${n_comps}"]}
    "varm.${out#*.}": {}
    "uns.${out#*.}": {}
    var.flag: {when: mask}
'''

    private static AnnData load(String caseName, String suffix = '.h5ad') {
        new AnnData(TEST_DATA_DIR.resolve(caseName + suffix))
    }

    private static Object declare(String yml, Map args) {
        def f = Files.createTempFile('meta', '.yml')
        f.text = yml
        new AnnDataExtension().declaration(f, args)
    }

    @Unroll
    def "fields and shapes agree across backends: #caseName"() {
        given:
        def fixtures = findAllFixtures().findAll { it.caseName == caseName }
        def views = fixtures.collect { new AnnData(it.path) }

        expect:
        fixtures.size() > 1
        views.collect { it.fields }.unique().size() == 1
        views.collect { v -> v.fields.collectEntries { [it, v.getShape(it)] } }.unique().size() == 1

        cleanup:
        views*.close()

        where:
        caseName << ['full_featured', 'x_none', 'obsp_sparse', 'obsm_dense', 'obsm_dataframe', 'x_sparse_csr']
    }

    def "fields are accessor strings, X only when present"() {
        when:
        def full = load('full_featured')
        def none = load('x_none')

        then:
        'X' in full.fields
        !('X' in none.fields)
        ['obsm.X_pca', 'obsm.X_umap', 'obsp.connectivities', 'layers.counts', 'layers.normalized'].every { it in full.fields }
        full.obs.colnames.every { "obs.${it}".toString() in full.fields }

        cleanup:
        full?.close()
        none?.close()
    }

    def "shapes of dense arrays and encoded groups"() {
        when:
        def ad = load('full_featured', '.zarr')

        then:
        ad.getShape('X') == [20, 10]                    // sparse: the group's shape attribute
        ad.getShape('obsm.X_umap') == [20, 2]           // dense array
        ad.getShape('obsp.connectivities') == [20, 20]
        ad.getShape('layers.missing') == null

        cleanup:
        ad?.close()
    }

    def "anndataMeta keeps aligned dims symbolic"() {
        when:
        def ad = load('full_featured')
        def meta = ext.anndataMeta(ad)

        then:
        meta.n_obs == 20 && meta.n_vars == 10
        meta.shapes['X'] == ['n_obs', 'n_vars']
        meta.shapes['obsm.X_umap'] == ['n_obs', 2]
        meta.shapes['obsp.connectivities'] == ['n_obs', 'n_obs']
        !meta.shapes.containsKey('obs.batch')

        cleanup:
        ad?.close()
    }

    def "declaration resolves templates; null params drop entries"() {
        when:
        def d = declare(PCA_YML, [n_comps: 30, use: 'layers.log1p', mask: null, out: 'obsm.pca'])

        then:
        d.reads.keySet() == ['layers.log1p'] as Set
        d.writes.keySet() == ['obsm.pca', 'varm.pca', 'uns.pca'] as Set
        d.writes['obsm.pca'].shape == ['n_obs', 30]
        d.reindexes == []
    }

    def "declaration needs every param explicitly, and only declared ones"() {
        when:
        declare(PCA_YML, args)

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(msg)

        where:
        args                                                                      | msg
        [n_comps: 30, use: 'X', mask: null]                                       | 'missing [out]'
        [n_comps: 30, use: 'X', mask: null, out: 'obsm.pca', key_added: 'pc']    | 'not declared'
    }

    def "checkFields fails before submission on a missing read or an overwrite"() {
        given:
        def d = declare(PCA_YML, [n_comps: 30, use: 'X', mask: null, out: 'obsm.pca'])

        when:
        ext.checkFields([id: 's1', fields: fields], 'SCANPY_PCA', d)

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(msg)

        where:
        fields                  | msg
        ['layers.counts']       | "reads [X], which no upstream step provides"
        ['X', 'obsm.pca']       | 'would overwrite [obsm.pca]'
    }

    def "withWrites adds writes; reindexing forgets n_obs"() {
        given:
        def d = declare(PCA_YML, [n_comps: 30, use: 'X', mask: null, out: 'obsm.pca'])
        def meta = [id: 's1', fields: ['X'], shapes: [X: ['n_obs', 'n_vars']], n_obs: 20, n_vars: 10]

        expect:
        ext.withWrites(meta, d).fields == ['X', 'obsm.pca', 'uns.pca', 'varm.pca']
        ext.withWrites(meta, d).shapes['obsm.pca'] == ['n_obs', 30]
        ext.withWrites(meta, d + [reindexes: ['obs']]).n_obs == null
    }

    def "checkConcat: aligned var and equal shapes only"() {
        given:
        def a = [id: 'a', fields: ['X', 'obsm.pca', 'var.g'], shapes: ['obsm.pca': ['n_obs', 30]], n_obs: 5, n_vars: 10]

        when:
        ext.checkConcat([a, a + [id: 'b']])
        def meta = ext.concatMeta([a, a + [id: 'b']])

        then:
        meta.n_obs == 10 && meta.fields == ['X', 'obsm.pca', 'var.g']

        when:
        ext.checkConcat([a, b])

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(msg)

        where:
        b                                                              | msg
        [id: 'b', fields: ['X'], shapes: [:], n_obs: 5, n_vars: 8]     | 'differ in n_vars'
        [id: 'b', fields: ['X', 'obsm.pca'], shapes: ['obsm.pca': ['n_obs', 20]], n_obs: 5, n_vars: 10] | 'obsm.pca differs in shape'
    }
}
