import XCTest
@testable import OpenAstroKit

private func le<T>(_ v: [T]) -> Data { v.withUnsafeBufferPointer { Data(buffer: $0) } }
private func json(_ o: [String: Any]) -> Data { try! JSONSerialization.data(withJSONObject: o) }

final class DecoderTests: XCTestCase {
    func testCells() throws {
        let xyz: [Float] = [0, 1, 2, 3, 4, 5, -1, 0, 9]
        var bin = le(xyz); bin.append(contentsOf: [0, 2, 1] as [UInt8])
        let c = try Cells3D(bin: bin, sidecar: json(["n_cells": 3, "states": ["A", "B", "C"]]))
        XCTAssertEqual(c.count, 3)
        XCTAssertEqual(c.position(1), SIMD3<Float>(3, 4, 5))
        XCTAssertEqual(c.stateName(1), "C")
        XCTAssertEqual(c.minXYZ, SIMD3<Float>(-1, 0, 2))
        XCTAssertEqual(c.maxXYZ, SIMD3<Float>(3, 4, 9))
        XCTAssertThrowsError(try Cells3D(bin: bin.prefix(20), sidecar: json(["n_cells": 3, "states": ["A"]])))
    }

    func testGene() throws {
        let g = try GeneExpression(bin: le([0, 1, 4] as [Float]),
                                   sidecar: json(["n_cells": 3, "unit": "u", "min": 0.0, "max": 4.0]), expectedCells: 3)
        XCTAssertEqual(g.maxValue, 4)
        XCTAssertEqual(g.bin(0, bins: 5), 0)
        XCTAssertEqual(g.bin(2, bins: 5), 4)
        XCTAssertThrowsError(try GeneExpression(bin: le([0] as [Float]), sidecar: json(["n_cells": 1]), expectedCells: 3))
    }

    func testScanMesh() throws {
        let pos: [Float] = [0, 0, 0, 1, 0, 0, 0, 1, 0]
        let idx: [UInt32] = [0, 1, 2]
        var bin = le(pos); bin.append(le(idx)); bin.append(le([Float.nan, 1, 2]))
        let m = try ScanMesh(bin: bin, sidecar: json(["label": "brain", "study": "2020-01-01", "n_vertices": 3, "n_triangles": 1]))
        XCTAssertEqual(m.vertexCount, 3); XCTAssertEqual(m.triangleCount, 1)
        XCTAssertTrue(m.scalars[0].isNaN)
        XCTAssertEqual(m.vertexNormals()[2], 1, accuracy: 1e-6)
        XCTAssertEqual(m.center, SIMD3<Float>(0.5, 0.5, 0))
        var bad = le(pos); bad.append(le([0, 1, 7] as [UInt32])); bad.append(le([Float(0), 0, 0]))
        XCTAssertThrowsError(try ScanMesh(bin: bad, sidecar: json(["n_vertices": 3, "n_triangles": 1])))
    }

    func testScanIndex() throws {
        let dir = FileManager.default.temporaryDirectory.appendingPathComponent("oa-\(UUID().uuidString)")
        try FileManager.default.createDirectory(at: dir, withIntermediateDirectories: true)
        defer { try? FileManager.default.removeItem(at: dir) }
        for n in ["mesh_2024-02-01_flair.bin", "mesh_2024-01-01_brain.bin", "mesh_2024-02-01_brain.bin", "other.bin"] {
            try Data().write(to: dir.appendingPathComponent(n))
        }
        let s = ScanIndex.studies(in: dir)
        XCTAssertEqual(s.map(\.study), ["2024-01-01", "2024-02-01"])
        XCTAssertEqual(Set(s[1].files.keys), ["brain", "flair"])
    }

    func testChainAndKaryotype() throws {
        let chain = json(["hypothesis": "HX", "links": ["L1"], "peptides": [
            ["peptide_no": 1, "peptide": "AAA", "gene": "G", "hla_class": "I", "L1_clonality": "PASS", "ccf_bg": 0.5, "extra": 1]]])
        let t = try ChainTable.decode(chain)
        XCTAssertEqual(t.peptides[0].l1Clonality, "PASS"); XCTAssertEqual(t.peptides[0].ccfBG, 0.5)
        let kar = json(["hypothesis": "HY", "genome": "GRCh38", "log2_cut": -0.4,
                        "chromosomes": [["chrom": "chr1", "length": 100]],
                        "segments": [["chrom": "chr1", "start": 0, "end": 50, "log2": -0.1, "cn": 2]],
                        "markers": [["gene": "HLA-A", "chrom": "chr6", "start": 1, "end": 2, "cegat_log2": -0.17]]])
        let k = try Karyotype.decode(kar)
        XCTAssertEqual(k.chromosomes[0].length, 100); XCTAssertEqual(k.markers?[0].cegatLog2, -0.17)
    }

    func testPoolMatrixAndResult() throws {
        let csv = "timepoint,pool,hla_class,cell_type,n_pep,resp,consistent,si\nV1,1,I,CD8,1,0,1,\nV1,1,I,CD4,1,1,1,\nV1,2,II,CD4,3,1,1,\nV1,2,II,CD8,3,0,1,\n"
        let u = try PoolMatrix.parse(csv: csv)
        XCTAssertEqual(u.count, 4)
        let m = PoolMatrix.matched(u)
        XCTAssertEqual(m.classI.count, 1); XCTAssertEqual(m.classII.count, 1)
        XCTAssertTrue(m.classII[0].responded); XCTAssertFalse(m.classI[0].responded)
        XCTAssertThrowsError(try PoolMatrix.parse(csv: "a,b\n1,2"))
        let r = try FindingResult.decode(json(["main": [
            "k_classII_CD4": 3, "n_classII_CD4": 4, "k_classI_CD8": 1, "n_classI_CD8": 4,
            "diff_pp": 50.0, "diff_ci_lo_pp": 10.0, "diff_ci_hi_pp": 70.0, "fisher_p": 0.01]]))
        XCTAssertEqual(r.main.diffPP, 50)
    }

    func testVolume() throws {
        // dims 3x2x2, x fastest
        let vox: [UInt8] = Array(0..<12)
        let aff: [[Double]] = [[2, 0, 0, 10], [0, 2, 0, 20], [0, 0, 2, 30], [0, 0, 0, 1]]
        let side = json(["study": "2024-01-02", "sequence": "flair", "dims": [3, 2, 2], "spacing_mm": [2.0, 2.0, 2.0],
                         "affine": aff, "window": ["low": 5.0, "high": 90.0]])
        let v = try Volume(bin: Data(vox), sidecar: side)
        XCTAssertEqual(v.dims, SIMD3(3, 2, 2))
        XCTAssertEqual(v.voxel(2, 1, 1), 11)
        XCTAssertEqual(v.slice(.axial, index: 1), [6, 7, 8, 9, 10, 11])
        XCTAssertEqual(v.slice(.coronal, index: 0), [0, 1, 2, 6, 7, 8])
        XCTAssertEqual(v.slice(.sagittal, index: 2), [2, 5, 8, 11])
        XCTAssertEqual(v.world(SIMD3(1, 1, 1)), SIMD3(12, 22, 32))
        XCTAssertEqual(v.windowHigh, 90)
        XCTAssertThrowsError(try Volume(bin: Data(vox.prefix(5)), sidecar: side))
    }

    func testTimelineCSV() throws {
        let csv = "date,end_date,date_precision,cancer,category,event,details,source\n"
            + "2024-05-01,,month,astro,treatment,Second,\"a, b \"\"q\"\"\nline\",src\n"
            + "2023-12-19,2024-05-15,day,astro,medication,First,d,s\n"
        let t = try TimelineCSV.parse(csv)
        XCTAssertEqual(t.count, 2)
        XCTAssertEqual(t[0].event, "First")
        XCTAssertEqual(t[0].endDate, "2024-05-15")
        XCTAssertEqual(t[1].details, "a, b \"q\"\nline")
        XCTAssertNil(t[1].endDate)
        XCTAssertThrowsError(try TimelineCSV.parse("date,event\n1,2\n"))
    }
}
