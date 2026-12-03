process COMPILE_PVACBIND {
    tag "${sampleName}"
    label 'compilePvacbind'
    cache false

    publishDir {
        "${params.outputDir}/finalresult/${sampleName}"
    }, mode: 'copy'

    input:
    tuple val(sampleName), val(resultDirs)

    output:
    tuple val(sampleName),
          path("${sampleName}_combined_filtered.tsv"),
          path("${sampleName}_combined_all_epitopes.tsv"),
          emit: results

    exec:
    // Combine one kind of pVACbind report across peptide sizes 8-11.
    // Columns are matched by name; a size missing a column gets NA.
    def combine = { String reportType, String outputName ->
        def reports = []
        def allColumns = []

        resultDirs.each { dir ->
            def size = dir.name - 'pvacbind_size'
            def report = dir.resolve("MHC_Class_I/${sampleName}.MHC_I.${reportType}.tsv")
            if (!report.exists()) return

            def header = report.toFile().withReader('UTF-8') { reader -> reader.readLine() }
            if (!header) error "Missing header in ${report}"

            def columns = header.split('\t', -1).toList()
            if (columns.contains('Size')) {
                error "Report already contains a column named Size: ${report}"
            }

            columns.each { column ->
                if (!allColumns.contains(column)) allColumns.add(column)
            }
            reports.add([size: size, file: report, columns: columns])
        }

        if (reports.isEmpty()) error "No ${reportType} reports found for ${sampleName}"

        task.workDir.resolve(outputName).toFile().withWriter('UTF-8') { writer ->
            writer.write("Size\t${allColumns.join('\t')}\n")

            reports.each { report ->
                def positions = allColumns.collect { column -> report.columns.indexOf(column) }

                report.file.toFile().withReader('UTF-8') { reader ->
                    reader.readLine()          // skip this report's header
                    def lineNumber = 1

                    reader.eachLine { line ->
                        lineNumber++
                        if (line.isEmpty()) return

                        def fields = line.split('\t', -1)
                        if (fields.length != report.columns.size()) {
                            error "Wrong number of fields in ${report.file} at line ${lineNumber}"
                        }

                        def values = positions.collect { p -> p < 0 ? 'NA' : fields[p] }
                        writer.write("${report.size}\t${values.join('\t')}\n")
                    }
                }
            }
        }
    }

    combine('filtered',     "${sampleName}_combined_filtered.tsv")
    combine('all_epitopes', "${sampleName}_combined_all_epitopes.tsv")
}
