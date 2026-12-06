import Foundation

/// Rows of Timeline_*.csv. Header: date,end_date,date_precision,cancer,category,event,details,source.
public struct TimelineEntry: Sendable, Equatable, Identifiable {
    public var id: Int
    public let date: String
    public let endDate: String?
    public let precision: String
    public let cancer: String
    public let category: String
    public let event: String
    public let details: String
    public let source: String
}

public enum TimelineCSV {
    public static let requiredColumns = ["date", "end_date", "date_precision", "cancer", "category", "event", "details", "source"]

    /// Quote-aware CSV parse (RFC 4180 quotes, embedded commas and newlines).
    public static func rows(_ text: String) -> [[String]] {
        var rows: [[String]] = [], row: [String] = [], field = ""
        var quoted = false
        var it = text.unicodeScalars.makeIterator()
        var pending: Unicode.Scalar? = nil
        func next() -> Unicode.Scalar? { if let p = pending { pending = nil; return p }; return it.next() }
        while let c = next() {
            if quoted {
                if c == "\"" {
                    if let n = it.next() { if n == "\"" { field.unicodeScalars.append("\"") } else { quoted = false; pending = n } }
                    else { quoted = false }
                } else { field.unicodeScalars.append(c) }
            } else if c == "\"" { quoted = true }
            else if c == "," { row.append(field); field = "" }
            else if c == "\n" || c == "\r" {
                if c == "\r", let n = it.next(), n != "\n" { pending = n }
                row.append(field); field = ""
                if !(row.count == 1 && row[0].isEmpty) { rows.append(row) }
                row = []
            } else { field.unicodeScalars.append(c) }
        }
        if !field.isEmpty || !row.isEmpty { row.append(field); rows.append(row) }
        return rows
    }

    public static func parse(_ text: String) throws -> [TimelineEntry] {
        let all = rows(text)
        guard let header = all.first else { throw DecodeError.badSidecar("empty timeline") }
        var col: [String: Int] = [:]
        for (i, h) in header.enumerated() { col[h.trimmingCharacters(in: .whitespaces)] = i }
        for r in requiredColumns where col[r] == nil { throw DecodeError.badSidecar("missing column \(r)") }
        func f(_ r: [String], _ k: String) -> String { let i = col[k]!; return i < r.count ? r[i] : "" }
        return all.dropFirst().enumerated().map { n, r in
            TimelineEntry(id: n, date: f(r, "date"), endDate: f(r, "end_date").isEmpty ? nil : f(r, "end_date"),
                          precision: f(r, "date_precision"), cancer: f(r, "cancer"), category: f(r, "category"),
                          event: f(r, "event"), details: f(r, "details"), source: f(r, "source"))
        }.sorted { ($0.date, $0.id) < ($1.date, $1.id) }
    }
}
