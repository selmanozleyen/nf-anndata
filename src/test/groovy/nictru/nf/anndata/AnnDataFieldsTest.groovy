package nictru.nf.anndata

import java.nio.file.Files

import acme.plugin.AnnDataExtension
import groovy.json.JsonSlurper
import org.yaml.snakeyaml.Yaml
import spock.lang.Shared
import spock.lang.Unroll

class AnnDataFieldsTest extends AnnDataTestBase {

    @Shared AnnDataExtension ext = new AnnDataExtension()
    static final List X = AnnDataFields.X

    // a pca-like module declaration
    static final String PCA_YAML = '''
name: scanpy_pca
anndata:
  params: [n_comps, use, mask, out]
  reads:
    - field: ${use}
    - field: ${mask}
  writes:
    - {field: "${out}", shape: [n_obs, "${n_comps}"]}
    - {field: [varm, "${out[1]}"], shape: [n_vars, "${n_comps}"]}
    - field: [uns, "${out[1]}_info"]
    - {field: [var, flag], when: mask}
'''
    static final Map PCA = [n_comps: 30, use: X, mask: null, out: ['obsm', 'pca']]

    private static Map declare(Map args, Closure edit = {}) {
        Map meta = new Yaml().load(PCA_YAML)
        edit(meta.anndata)
        AnnDataFields.declaration(meta, args)
    }

    private static AnnData load(String caseName, String suffix = '.h5ad') {
        new AnnData(TEST_DATA_DIR.resolve(caseName + suffix))
    }

    @Unroll
    def "fields and shapes agree across backends: #caseName"() {
        given:
        def views = findAllFixtures().findAll { it.caseName == caseName }.collect { new AnnData(it.path) }

        expect:
        views.size() > 1
        views.collect { it.fields }.unique().size() == 1
        views.collect { v -> v.fields.collectEntries { [it, v.getShape(it)] } }.unique().size() == 1

        cleanup:
        views*.close()

        where:
        caseName << ['full_featured', 'x_none', 'obsp_sparse', 'obsm_dense', 'obsm_dataframe', 'x_sparse_csr']
    }

    def "fields are anndata.acc JSON lists (plain ArrayLists, cacheable), X only when present"() {
        when:
        def full = load('full_featured')
        def none = load('x_none')

        then:
        X in full.fields
        !(X in none.fields)
        [['obsm', 'X_pca'], ['obsp', 'connectivities'], ['layers', 'counts']].every { it in full.fields }
        full.obs.colnames.every { ['obs', it] in full.fields }
        full.fields.every { it.getClass() == ArrayList }

        cleanup:
        full?.close()
        none?.close()
    }

    def "shapes of dense arrays and encoded groups; null when absent"() {
        when:
        def ad = load('full_featured', '.zarr')

        then:
        ad.getShape(X) == [20L, 10L]
        ad.getShape(['obsm', 'X_umap']) == [20L, 2L]
        ad.getShape(['layers', 'missing']) == null
        ad.getShape(['varp', 'missing']) == null

        cleanup:
        ad?.close()
    }

    def "anndataMeta keeps informative shapes only"() {
        when:
        def meta = ext.anndataMeta(TEST_DATA_DIR.resolve('full_featured.h5ad'))

        then:
        meta.n_vars == 10
        meta.shapes[['obsm', 'X_umap']] == ['n_obs', 2L]
        !meta.shapes.containsKey(X) && !meta.shapes.containsKey(['obsp', 'connectivities'])
    }

    def "declaration fills templates; null params drop entries, or leave a shape dim unknown"() {
        when:
        def d = declare(PCA)

        then:
        d.reads == [X]
        d.writes*.field == [['obsm', 'pca'], ['varm', 'pca'], ['uns', 'pca_info']]
        d.writes[0].shape == ['n_obs', 30]
        d.field_params as Set == ['use', 'mask', 'out'] as Set
        declare(PCA + [mask: ['var', 'hvg']]).writes*.field.contains(['var', 'flag'])
        declare(PCA + [n_comps: null]).writes[0] == [field: ['obsm', 'pca'], shape: ['n_obs', null]]
        declare(PCA + [out: ['obsm', "${'pc'}a"]]).writes[0].field[1].getClass() == String   // GString keys become Strings
    }

    def "declaration errors instead of silently dropping"() {
        when:
        declare(args, edit)

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(msg)

        where:
        args                                  | edit                                                    | msg
        PCA.findAll { k, v -> k != 'out' }    | {}                                                      | 'missing [out]'
        PCA + [key_added: 'pc']               | {}                                                      | 'not declared under anndata.params'
        PCA                                   | { it.writes[2].field = ['uns', '${key}'] }             | 'key is not a declared param'
        PCA                                   | { it.writes[3].when = 'maks' }                          | 'maks is not a declared param'
        PCA                                   | { it.writes[2].field = ['uns', '${out[2]}'] }          | 'has no element 2'
        PCA                                   | { it.writes[2].field = ['uns', '${use[1]}_x'] }        | 'use[1] is null'
        PCA                                   | { it.writes[2].field = ['uns', 'x_${n_comps}_${use}'] } | "can't put use"
        PCA + [out: ['obsm', 'pca', 0]]       | {}                                                      | 'not a whole field'
        PCA                                   | { it.writes[2].field = ['obsm', 1] }                    | 'not a whole field'
    }

    def "anndataStep fails before submission on a missing read, an overwrite or a meta without fields"() {
        given:
        def dir = Files.createTempDirectory('module')
        dir.resolve('meta.yml').text = PCA_YAML

        when:
        ext.anndataStep(meta, dir, PCA)

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(msg)

        cleanup:
        dir.toFile().deleteDir()

        where:
        meta                                         | msg
        [id: 's1', fields: [['layers', 'counts']]]   | 'reads [[layers, null]], which no upstream step provides'
        [id: 's1', fields: [X, ['obsm', 'pca']]]     | 'would overwrite [[obsm, pca]]'
        [id: 's1']                                   | 'meta has no `fields` list'
    }

    def "anndataStep: meta with the writes and informative shapes; decl_json is a quoted JSON string"() {
        given:
        def dir = Files.createTempDirectory('module')
        dir.resolve('meta.yml').text = PCA_YAML

        when:
        def step = ext.anndataStep([id: 's1', fields: [X], shapes: [:], n_vars: 10], dir, PCA)

        then:
        step.meta.fields == [X, ['obsm', 'pca'], ['uns', 'pca_info'], ['varm', 'pca']]
        step.meta.shapes == [(['obsm', 'pca']): ['n_obs', 30], (['varm', 'pca']): ['n_vars', 30]]
        new JsonSlurper().parseText(new JsonSlurper().parseText(step.decl_json) as String) == step.decl

        cleanup:
        dir.toFile().deleteDir()
    }
}
