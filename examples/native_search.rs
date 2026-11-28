//! Small validation driver. Search/results stay in memory; tabular display is stdout.
use btyper_blast::{
    report::AlignmentReport, NucleotideDatabase, NucleotideTask, PreparedNucleotideBatch,
    PreparedNucleotideQuery, PreparedProteinBatch, PreparedProteinQuery,
};
use std::{
    error::Error,
    fs::File,
    io::{self, BufRead, BufReader, Write},
};

/// Read query IDs and residue bytes from a FASTA file.
fn read_queries(path: &str) -> Result<Vec<(String, Vec<u8>)>, Box<dyn Error>> {
    let mut records = Vec::new();
    let mut current: Option<(String, Vec<u8>)> = None;
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if let Some(header) = line.strip_prefix('>') {
            if let Some(record) = current.take() {
                records.push(record);
            }
            let id = header
                .split_whitespace()
                .next()
                .ok_or("empty FASTA identifier")?;
            current = Some((id.to_owned(), Vec::new()));
        } else if !line.trim().is_empty() {
            let record = current
                .as_mut()
                .ok_or("query residues before FASTA header")?;
            record
                .1
                .extend(line.bytes().filter(|b| !b.is_ascii_whitespace()));
        }
    }
    if let Some(record) = current {
        records.push(record);
    }
    if records.is_empty() {
        return Err("query FASTA is empty".into());
    }
    Ok(records)
}
/// Write the extended alignment row used by the differential validation scripts.
fn write_hit(
    output: &mut impl Write,
    query_id: &str,
    subject_id: &str,
    h: AlignmentReport,
) -> io::Result<()> {
    writeln!(
        output,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.17e}\t{:.17e}\t{}\t{}\t{}",
        query_id,
        subject_id,
        h.qstart,
        h.qend,
        h.sstart,
        h.send,
        h.qframe,
        h.sframe,
        h.length,
        h.nident,
        h.mismatch,
        h.gaps,
        h.gapopen,
        h.score,
        h.bitscore,
        h.evalue,
        h.btop,
        h.qseq,
        h.sseq
    )
}
/// Output modes supported by the example driver.
enum OutputFormat {
    Validation,
    RawJson,
    Outfmt6,
}

/// Run a native FASTA search and stream its results to standard output.
fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (format, paths) = match args.split_first() {
        Some((flag, rest)) if flag == "--raw-json" => (OutputFormat::RawJson, rest),
        Some((flag, rest)) if flag == "--outfmt6" => (OutputFormat::Outfmt6, rest),
        _ => (OutputFormat::Validation, args.as_slice()),
    };
    let [task_name, database_path, query_path] = paths else {
        return Err(
            "usage: native_search [--raw-json|--outfmt6] <megablast|blastn|tblastn> <database.fna> <queries.fasta>".into(),
        );
    };
    if task_name == "tblastn" {
        return protein_search(database_path, query_path, format);
    }
    let task = match task_name.as_str() {
        "megablast" => NucleotideTask::Megablast,
        "blastn" => NucleotideTask::Blastn,
        _ => return Err("expected megablast or blastn".into()),
    };
    let database = NucleotideDatabase::from_fasta(BufReader::new(File::open(database_path)?))?;
    let queries = read_queries(query_path)?
        .into_iter()
        .map(|(id, seq)| PreparedNucleotideQuery::new(id, &seq, task))
        .collect::<Result<Vec<_>, _>>()?;
    let batch = PreparedNucleotideBatch::new(&queries)?;
    let results = batch.search(&database)?;
    let mut output = io::BufWriter::new(io::stdout().lock());
    match format {
        OutputFormat::Outfmt6 => results.write_outfmt6(&batch, &database, &mut output)?,
        OutputFormat::RawJson => write_raw_results(&mut output, &results.results)?,
        OutputFormat::Validation => {
            results.try_for_each_alignment(&batch, &database, |query_id, subject_id, hit| {
                write_hit(&mut output, query_id, subject_id, hit).map_err(Box::<dyn Error>::from)
            })?;
        }
    }
    output.flush()?;
    Ok(())
}

/// Run the translated-subject search and write the selected output format.
fn protein_search(
    database_path: &str,
    query_path: &str,
    format: OutputFormat,
) -> Result<(), Box<dyn Error>> {
    let database = NucleotideDatabase::from_fasta(BufReader::new(File::open(database_path)?))?;
    let queries = read_queries(query_path)?
        .into_iter()
        .map(|(id, seq)| PreparedProteinQuery::new(id, &seq))
        .collect::<Result<Vec<_>, _>>()?;
    let batch = PreparedProteinBatch::new(&queries)?;
    let results = batch.search(&database)?;
    let mut output = io::BufWriter::new(io::stdout().lock());
    match format {
        OutputFormat::Outfmt6 => results.write_outfmt6(&batch, &database, &mut output)?,
        OutputFormat::RawJson => write_raw_results(&mut output, &results.results)?,
        OutputFormat::Validation => {
            results.try_for_each_alignment(&batch, &database, |query_id, subject_id, hit| {
                write_hit(&mut output, query_id, subject_id, hit).map_err(Box::<dyn Error>::from)
            })?;
        }
    }
    output.flush()?;
    Ok(())
}

/// Write one JSON line for each native result, query, subject list and HSP.
fn write_raw_results(
    output: &mut impl Write,
    results: &btyper_blast::core::blast_hits::BlastHSPResults,
) -> io::Result<()> {
    writeln!(
        output,
        "{{\"kind\":\"results\",\"num_queries\":{}}}",
        results.num_queries
    )?;
    for (query_index, hitlist) in results.hitlist_array.iter().enumerate() {
        let count = hitlist.as_ref().map_or(0, |list| list.hsplist_count);
        writeln!(
            output,
            "{{\"kind\":\"query\",\"query_index\":{},\"hsplist_count\":{}}}",
            query_index, count
        )?;
        let Some(hitlist) = hitlist else { continue };
        for (subject_list_index, list) in hitlist.hsplist_array[..count as usize].iter().enumerate()
        {
            let Some(list) = list else { continue };
            writeln!(output, "{{\"kind\":\"subject\",\"query_index\":{},\"subject_list_index\":{},\"oid\":{},\"list_query_index\":{},\"hspcnt\":{},\"best_evalue\":{:.17e},\"best_evalue_bits\":\"{:016x}\"}}", query_index, subject_list_index, list.oid,list.query_index,list.hspcnt,list.best_evalue,list.best_evalue.to_bits())?;
            for (hsp_index, hsp) in list.hsp_array[..list.hspcnt as usize].iter().enumerate() {
                let Some(hsp) = hsp else { continue };
                write!(output, "{{\"kind\":\"hsp\",\"query_index\":{},\"subject_list_index\":{},\"oid\":{},\"hsp_index\":{},\"score\":{},\"num_ident\":{},\"num_positives\":{},\"bit_score\":{:.17e},\"bit_score_bits\":\"{:016x}\",\"evalue\":{:.17e},\"evalue_bits\":\"{:016x}\",\"context\":{},\"num\":{},\"comp_adjustment_method\":{},\"query\":", query_index,subject_list_index,list.oid,hsp_index,hsp.score,hsp.num_ident,hsp.num_positives,hsp.bit_score,hsp.bit_score.to_bits(),hsp.evalue,hsp.evalue.to_bits(),hsp.context,hsp.num,hsp.comp_adjustment_method)?;
                write_raw_segment(output, &hsp.query)?;
                write!(output, ",\"subject\":")?;
                write_raw_segment(output, &hsp.subject)?;
                write!(output, ",\"gap_info\":")?;
                if let Some(script) = &hsp.gap_info {
                    write!(output, "{{\"size\":{},\"op_type\":[", script.size)?;
                    for i in 0..script.size as usize {
                        if i != 0 {
                            write!(output, ",")?;
                        }
                        write!(output, "{}", script.op_type[i] as i32)?;
                    }
                    write!(output, "],\"num\":[")?;
                    for i in 0..script.size as usize {
                        if i != 0 {
                            write!(output, ",")?;
                        }
                        write!(output, "{}", script.num[i])?;
                    }
                    write!(output, "]}}")?;
                } else {
                    write!(output, "null")?;
                }
                writeln!(output, "}}")?;
            }
        }
    }
    Ok(())
}
/// Write a native segment and its context-local coordinates as JSON.
fn write_raw_segment(
    output: &mut impl Write,
    segment: &btyper_blast::core::blast_hits::BlastSeg,
) -> io::Result<()> {
    write!(
        output,
        "{{\"frame\":{},\"offset\":{},\"end\":{},\"gapped_start\":{}}}",
        segment.frame, segment.offset, segment.end, segment.gapped_start
    )
}
