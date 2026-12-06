import Foundation
import Observation
import OpenAstroKit

/// Holds runtime-imported exports in Application Support. Nothing is read from the app bundle.
@Observable
@MainActor
final class ExportStore {
    static let analysisFolders = ["H001", "H002", "H004", "H005", "H010", "H019", "scan_volume", "gate"]

    var revision = 0
    var importError: String?

    var root: URL {
        let base = FileManager.default.urls(for: .applicationSupportDirectory, in: .userDomainMask)[0]
        return base.appendingPathComponent("OpenAstro/Exports", isDirectory: true)
    }

    func folder(_ id: String) -> URL { root.appendingPathComponent(id, isDirectory: true) }
    func has(_ id: String) -> Bool { FileManager.default.fileExists(atPath: folder(id).path) }

    /// Copies the analysis folders found in the picked directory (or one level below it) into Application Support.
    func importFolder(_ picked: URL) {
        let scoped = picked.startAccessingSecurityScopedResource()
        defer { if scoped { picked.stopAccessingSecurityScopedResource() } }
        let fm = FileManager.default
        do {
            var source = picked
            if !Self.analysisFolders.contains(where: { fm.fileExists(atPath: picked.appendingPathComponent($0).path) }) {
                let nested = picked.appendingPathComponent("out")
                if Self.analysisFolders.contains(where: { fm.fileExists(atPath: nested.appendingPathComponent($0).path) }) {
                    source = nested
                }
            }
            try fm.createDirectory(at: root, withIntermediateDirectories: true)
            var copied = 0
            for id in Self.analysisFolders {
                let src = source.appendingPathComponent(id)
                guard fm.fileExists(atPath: src.path) else { continue }
                let dst = folder(id)
                if fm.fileExists(atPath: dst.path) { try fm.removeItem(at: dst) }
                try fm.copyItem(at: src, to: dst)
                copied += 1
            }
            var rv = URLResourceValues(); rv.isExcludedFromBackup = true
            var r = root
            try r.setResourceValues(rv)
            for id in Self.analysisFolders where has(id) {
                var f = folder(id)
                try f.setResourceValues(rv)
            }
            importError = copied == 0 ? "No H001, H002, H004, H005, H010, H019 or scan_volume folder found." : nil
            revision += 1
        } catch {
            importError = error.localizedDescription
        }
    }

    func loadCells() throws -> Cells3D {
        let d = folder("H002")
        return try Cells3D(bin: Data(contentsOf: d.appendingPathComponent("cells.bin")),
                           sidecar: Data(contentsOf: d.appendingPathComponent("cells.json")))
    }

    func geneNames() -> [String] {
        let d = folder("H002").appendingPathComponent("genes")
        let names = (try? FileManager.default.contentsOfDirectory(atPath: d.path)) ?? []
        return names.filter { $0.hasSuffix(".bin") }.map { String($0.dropLast(4)) }.sorted()
    }

    func loadGene(_ name: String, cells: Int) throws -> GeneExpression {
        let d = folder("H002").appendingPathComponent("genes")
        return try GeneExpression(bin: Data(contentsOf: d.appendingPathComponent("\(name).bin")),
                                  sidecar: Data(contentsOf: d.appendingPathComponent("\(name).json")), expectedCells: cells)
    }

    func scanStudies() -> [(study: String, files: [String: ScanFile])] {
        ScanIndex.studies(in: folder("H010"))
    }

    func loadMesh(_ f: ScanFile) throws -> ScanMesh {
        try ScanMesh(bin: Data(contentsOf: f.binURL), sidecar: Data(contentsOf: f.sidecarURL))
    }

    func loadFinding() throws -> (units: [PoolUnit], result: FindingResult) {
        let d = folder("H019")
        let csv = try String(contentsOf: d.appendingPathComponent("H019_pool_x_draw_matrix.csv"), encoding: .utf8)
        let res = try FindingResult.decode(Data(contentsOf: d.appendingPathComponent("H019_results.json")))
        return (try PoolMatrix.parse(csv: csv), res)
    }

    func volumeStudies() -> [(study: String, files: [String: VolumeFile])] {
        VolumeIndex.studies(in: folder("scan_volume"))
    }

    func loadVolume(_ f: VolumeFile) throws -> Volume {
        try Volume(bin: Data(contentsOf: f.binURL), sidecar: Data(contentsOf: f.sidecarURL))
    }

    func flairMesh(for study: String) -> ScanMesh? {
        guard let f = scanStudies().first(where: { $0.study == study })?.files["flair"] else { return nil }
        return try? loadMesh(f)
    }

    struct GateRow: Decodable, Identifiable { let id: String; let title: String; let status: String; let tier: String; let unmet: [String] }

    /// research/out/gate/gate.json, written by `harness/ledger.py gate --json`.
    func loadGate() -> [GateRow] {
        guard let d = try? Data(contentsOf: folder("gate").appendingPathComponent("gate.json")) else { return [] }
        return (try? JSONDecoder().decode([GateRow].self, from: d)) ?? []
    }

    /// research/out/H005/summary.json as a dictionary.
    func h005Summary() -> [String: Any] {
        guard let d = try? Data(contentsOf: folder("H005").appendingPathComponent("summary.json")),
              let o = try? JSONSerialization.jsonObject(with: d) as? [String: Any] else { return [:] }
        return o
    }

    /// Sidecar value for a scan mesh, e.g. band_mm_right.
    func sidecarDouble(_ f: ScanFile, _ key: String) -> Double? {
        guard let d = try? Data(contentsOf: f.sidecarURL),
              let o = try? JSONSerialization.jsonObject(with: d) as? [String: Any] else { return nil }
        return (o[key] as? NSNumber)?.doubleValue
    }

    var timelineURL: URL { root.appendingPathComponent("Timeline.csv") }
    var hasTimeline: Bool { FileManager.default.fileExists(atPath: timelineURL.path) }

    /// Copies the picked timeline CSV into Application Support, excluded from backup.
    func importTimeline(_ picked: URL) {
        let scoped = picked.startAccessingSecurityScopedResource()
        defer { if scoped { picked.stopAccessingSecurityScopedResource() } }
        do {
            let text = try String(contentsOf: picked, encoding: .utf8)
            _ = try TimelineCSV.parse(text)
            try FileManager.default.createDirectory(at: root, withIntermediateDirectories: true)
            try text.write(to: timelineURL, atomically: true, encoding: .utf8)
            var u = timelineURL
            var rv = URLResourceValues(); rv.isExcludedFromBackup = true
            try u.setResourceValues(rv)
            importError = nil
            revision += 1
        } catch {
            importError = "Timeline import failed: \(error.localizedDescription)"
        }
    }

    func loadTimeline() -> [TimelineEntry] {
        guard let t = try? String(contentsOf: timelineURL, encoding: .utf8) else { return [] }
        return (try? TimelineCSV.parse(t)) ?? []
    }
}
