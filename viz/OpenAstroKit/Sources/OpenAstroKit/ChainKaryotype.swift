import Foundation

/// research/out/H004/chain.json
public struct ChainTable: Codable, Sendable {
    public struct Peptide: Codable, Sendable, Identifiable {
        public var id: Int { peptideNo }
        public let peptideNo: Int
        public let peptide: String
        public let gene: String?
        public let protein: String?
        public let hlaClass: String?
        public let hla: String?
        public let l1Clonality: String?
        public let l2Expression: String?
        public let l3Binder: String?
        public let l4CellState: String?
        public let ccfCegat: Double?
        public let ccfBG: Double?
        public let tpmCegat: Double?
        public let tpmBG: Double?
        public let firstFailingLink: String?
        public let nFailingLinks: Int?

        enum CodingKeys: String, CodingKey {
            case peptideNo = "peptide_no", peptide, gene, protein
            case hlaClass = "hla_class", hla
            case l1Clonality = "L1_clonality", l2Expression = "L2_expression"
            case l3Binder = "L3_binder", l4CellState = "L4_cell_state"
            case ccfCegat = "ccf_cegat", ccfBG = "ccf_bg", tpmCegat = "tpm_cegat", tpmBG = "tpm_bg"
            case firstFailingLink = "first_failing_link", nFailingLinks = "n_failing_links"
        }
    }
    public let hypothesis: String
    public let links: [String]
    public let thresholds: [String: Double]?
    public let peptides: [Peptide]

    public static func decode(_ data: Data) throws -> ChainTable {
        try JSONDecoder().decode(ChainTable.self, from: data)
    }
}

/// research/out/H001/karyotype.json
public struct Karyotype: Codable, Sendable {
    public struct Chromosome: Codable, Sendable { public let chrom: String; public let length: Int }
    public struct Segment: Codable, Sendable {
        public let chrom: String; public let start: Int; public let end: Int
        public let log2: Double?; public let cn: Int?
    }
    public struct Marker: Codable, Sendable {
        public let gene: String; public let chrom: String; public let start: Int; public let end: Int
        public let cegatLog2: Double?; public let bostongeneCN: Int?
        enum CodingKeys: String, CodingKey {
            case gene, chrom, start, end
            case cegatLog2 = "cegat_log2", bostongeneCN = "bostongene_cn"
        }
    }
    public let hypothesis: String
    public let genome: String
    public let log2Cut: Double?
    public let chromosomes: [Chromosome]
    public let segments: [Segment]
    public let markers: [Marker]?
    public let sources: [String]?

    enum CodingKeys: String, CodingKey {
        case hypothesis, genome, log2Cut = "log2_cut", chromosomes, segments, markers, sources
    }

    public static func decode(_ data: Data) throws -> Karyotype {
        try JSONDecoder().decode(Karyotype.self, from: data)
    }
}
