import Foundation

/// One pool x draw unit from H019_pool_x_draw_matrix.csv.
public struct PoolUnit: Sendable, Equatable {
    public let draw: String
    public let pool: Int
    public let hlaClass: String
    public let cellType: String
    public let nPeptides: Int
    public let responded: Bool
}

public enum PoolMatrix {
    /// Columns: timepoint,pool,hla_class,cell_type,n_pep,resp,consistent,si
    public static func parse(csv: String) throws -> [PoolUnit] {
        var lines = csv.split(whereSeparator: \.isNewline).map(String.init)
        guard !lines.isEmpty else { throw DecodeError.badSidecar("empty csv") }
        let header = lines.removeFirst().split(separator: ",", omittingEmptySubsequences: false).map(String.init)
        func col(_ n: String) throws -> Int {
            guard let i = header.firstIndex(of: n) else { throw DecodeError.badSidecar("column \(n)") }
            return i
        }
        let (d, p, h, c, n, r) = (try col("timepoint"), try col("pool"), try col("hla_class"),
                                  try col("cell_type"), try col("n_pep"), try col("resp"))
        return try lines.map { line in
            let f = line.split(separator: ",", omittingEmptySubsequences: false).map(String.init)
            guard f.count > max(d, p, h, c, n, r), let pool = Int(f[p]), let np = Int(f[n]), let resp = Double(f[r]) else {
                throw DecodeError.badSidecar("row \(line)")
            }
            return PoolUnit(draw: f[d], pool: pool, hlaClass: f[h], cellType: f[c], nPeptides: np, responded: resp >= 1)
        }
    }

    /// Matched comparison: class I scored on CD8, class II scored on CD4.
    public static func matched(_ units: [PoolUnit]) -> (classI: [PoolUnit], classII: [PoolUnit]) {
        (units.filter { $0.hlaClass == "I" && $0.cellType == "CD8" },
         units.filter { $0.hlaClass == "II" && $0.cellType == "CD4" })
    }
}

/// `main` block of research/out/H019/H019_results.json.
public struct FindingResult: Codable, Sendable {
    public struct Main: Codable, Sendable {
        public let kClassIICD4: Int, nClassIICD4: Int, kClassICD8: Int, nClassICD8: Int
        public let diffPP: Double, diffCILoPP: Double, diffCIHiPP: Double, fisherP: Double
        enum CodingKeys: String, CodingKey {
            case kClassIICD4 = "k_classII_CD4", nClassIICD4 = "n_classII_CD4"
            case kClassICD8 = "k_classI_CD8", nClassICD8 = "n_classI_CD8"
            case diffPP = "diff_pp", diffCILoPP = "diff_ci_lo_pp", diffCIHiPP = "diff_ci_hi_pp", fisherP = "fisher_p"
        }
    }
    public let main: Main

    public static func decode(_ data: Data) throws -> FindingResult {
        try JSONDecoder().decode(FindingResult.self, from: data)
    }
}
