use indicatif::ProgressBar;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;

use num_format::{Locale, ToFormattedString};

use atty::is;

use std::io::Write;
use std::time::{Duration, SystemTime};

use chrono::{DateTime, Utc};

use std::fmt;

/// Fixed-width signed integer histogram used for cheap diagnostics.
///
/// Values below/above the configured range are accumulated in underflow/overflow
/// counters, so memory use is bounded regardless of the observed values.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SignedHistogram {
    min: i32,
    max: i32,
    counts: Vec<usize>,
    underflow: usize,
    overflow: usize,
}

impl SignedHistogram {
    pub fn new(min: i32, max: i32) -> Self {
        assert!(min <= max, "histogram minimum must not exceed maximum");
        Self {
            min,
            max,
            counts: vec![0; (max - min + 1) as usize],
            underflow: 0,
            overflow: 0,
        }
    }

    pub fn observe(&mut self, value: i32) {
        if value < self.min {
            self.underflow += 1;
        } else if value > self.max {
            self.overflow += 1;
        } else {
            self.counts[(value - self.min) as usize] += 1;
        }
    }

    fn merge(&mut self, other: &Self) {
        assert_eq!(
            (self.min, self.max),
            (other.min, other.max),
            "cannot merge histograms with different ranges"
        );
        self.underflow += other.underflow;
        self.overflow += other.overflow;
        for (a, b) in self.counts.iter_mut().zip(&other.counts) {
            *a += *b;
        }
    }

    fn is_empty(&self) -> bool {
        self.underflow == 0 && self.overflow == 0 && self.counts.iter().all(|&n| n == 0)
    }
}

/// RunStats captures all mapping data and is a way to easily copy this data over multiple analysis runs.
#[derive(Debug)]
pub struct RunStats {
    /// reads that did not pass the filters
    pub quality: usize,
    pub length: usize,
    analyzed: usize,
    pub n_s: usize,
    pub poly_a: usize,
    /// reads that had no cell id
    pub no_sample: usize,
    /// reads that have no match in the geneIds object
    pub no_data: usize,
    /// reads with cell id and gene id
    pub ok_reads: usize,
    /// reads with cell_id - gene_id is not checked
    pub cellular_reads: usize,
    pub multimapper: usize,
    /// reads that are duplicates on the UMI level per cell and gene
    pub pcr_duplicates: usize,
    /// the amount of ok_reads after which to write a entry into the log file
    pub split: usize,
    /// the others are explained in the quantify_rhapsody.rs file.
    log_iter: usize,
    pub log_writer: Option<File>,
    pub min_quality: f32,
    pub max_reads: usize,
    pub local_dup: usize,
    pub total: usize,
    pub absolute_start: SystemTime,
    realtive_start: Option<SystemTime>,
    tmp_counter: Option<SystemTime>,
    pub single_processor_time: Duration,
    pub multi_processor_time: Duration,
    pub file_io_time: Duration,
    pub subprocess_time: Duration,
    /// Active named timers. Named timers are independent of the legacy relative stopwatch
    /// and may overlap or nest.
    named_timer_starts: HashMap<String, SystemTime>,
    /// Accumulated wall-clock duration for each named timer.
    pub named_timings: HashMap<String, Duration>,
    pub reads_log: BTreeMap<String, usize>,
    pub error_counts: HashMap<String, usize>, // To store error types and their counts
    /// Bounded named diagnostic histograms.
    pub signed_histograms: BTreeMap<String, SignedHistogram>,
    // log should also print (if not likely to tty)
    #[allow(dead_code)]
    std_out_is_tty: bool,
    pub hist: Vec<usize>,
}

impl fmt::Display for RunStats {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // --- helpers ---



        let analyzed = if self.analyzed == 0 {
            self.total
        } else {
            self.analyzed
        };
        let unknown = self.quality + self.length + self.n_s + self.poly_a;

        // Header
        writeln!(f, "RunStats")?;
        writeln!(f, "  started: {}", {
            let started: DateTime<Utc> = self.absolute_start.into();
            started.to_string()
        })?;
        writeln!(f)?;

        // Core counters. Only print this legacy summary when at least one
        // of its counters is actually populated. Some tools use RunStats
        // purely for named/read-type counters and would otherwise get a
        // misleading block of zeros just because `total` is known.
        let has_core_counts = self.cellular_reads > 0
            || self.ok_reads > 0
            || self.no_sample > 0
            || self.no_data > 0
            || self.multimapper > 0
            || self.pcr_duplicates > 0
            || unknown > 0;
        if self.total > 0 && has_core_counts {
            writeln!(f, "Counts")?;
            writeln!(
                f,
                "  total reads        : {}",
                self.total.to_formatted_string(&Locale::en)
            )?;
            writeln!(
                f,
                "  cellular reads     : {} ({:.2}% of total)",
                self.cellular_reads.to_formatted_string(&Locale::en),
                RunStats::pct(self.cellular_reads, self.total)
            )?;
            writeln!(
                f,
                "  ok reads           : {} ({:.2}% of analyzed)",
                self.ok_reads.to_formatted_string(&Locale::en),
                RunStats::pct(self.ok_reads, analyzed)
            )?;
            writeln!(
                f,
                "  no cell id         : {} ({:.2}% of total)",
                self.no_sample.to_formatted_string(&Locale::en),
                RunStats::pct(self.no_sample, self.total)
            )?;
            writeln!(
                f,
                "  no gene id         : {} ({:.2}% of total)",
                self.no_data.to_formatted_string(&Locale::en),
                RunStats::pct(self.no_data, self.total)
            )?;
            writeln!(
                f,
                "  multimapper        : {} ({:.2}% of analyzed)",
                self.multimapper.to_formatted_string(&Locale::en),
                RunStats::pct(self.multimapper, analyzed)
            )?;
            writeln!(
                f,
                "  pcr duplicates     : {}",
                self.pcr_duplicates.to_formatted_string(&Locale::en)
            )?;
            writeln!(
                f,
                "  filtered (unknown) : {} ({:.2}% of total)",
                unknown.to_formatted_string(&Locale::en),
                RunStats::pct(unknown, self.total)
            )?;
            writeln!(
                f,
                "    -> bad quality   : {} ({:.2}% of total)",
                self.quality.to_formatted_string(&Locale::en),
                RunStats::pct(self.quality, self.total)
            )?;
            writeln!(
                f,
                "    -> too short     : {} ({:.2}% of total)",
                self.length.to_formatted_string(&Locale::en),
                RunStats::pct(self.length, self.total)
            )?;
            writeln!(
                f,
                "    -> N's           : {} ({:.2}% of total)",
                self.n_s.to_formatted_string(&Locale::en),
                RunStats::pct(self.n_s, self.total)
            )?;
            writeln!(
                f,
                "    -> polyA         : {} ({:.2}% of total)",
                self.poly_a.to_formatted_string(&Locale::en),
                RunStats::pct(self.poly_a, self.total)
            )?;
            writeln!(f)?;
        }

        // Read-type breakdown (if any)
        if !self.reads_log.is_empty() {
            let total = if self.total > 0 {
                self.total
            } else {
                self.get_issue_count("reads_processed")
                    .max(self.get_issue_count("bam_records_seen"))
                    .max(1)
            };
            writeln!(
                f,
                "Read types (n={})",
                total.to_formatted_string(&Locale::en)
            )?;
            writeln!(
                f,
                "  {:<32} {:<15} {}",
                "Type", "Count", "Fraction total [%]"
            )?;
            writeln!(f, "  {}", "-".repeat(32 + 1 + 15 + 19))?;
            for (name, value) in &self.reads_log {
                if name.starts_with("primer provenance ")
                    || name.starts_with("contig absent from splice index: ")
                {
                    continue;
                }
                writeln!(
                    f,
                    "  {:<32} {:<15} {:.2}",
                    format!("{name}:"),
                    value.to_formatted_string(&Locale::en),
                    RunStats::pct(*value, total)
                )?;
            }
            writeln!(f)?;

            let provenance: Vec<_> = self
                .reads_log
                .iter()
                .filter(|(name, _)| name.starts_with("primer provenance "))
                .collect();
            if !provenance.is_empty() {
                writeln!(f, "Primer provenance")?;
                writeln!(f, "-----------------")?;
                for (name, value) in provenance {
                    let label = name.strip_prefix("primer provenance ").unwrap_or(name);
                    writeln!(
                        f,
                        "  {:<24} {:<15} {:.2}",
                        format!("{label}:"),
                        value.to_formatted_string(&Locale::en),
                        RunStats::pct(*value, total)
                    )?;
                }
                writeln!(f)?;
            }

            let missing_contigs: Vec<_> = self
                .reads_log
                .iter()
                .filter_map(|(name, value)| {
                    name.strip_prefix("contig absent from splice index: ")
                        .map(|contig| (contig, value))
                })
                .collect();
            if !missing_contigs.is_empty() {
                writeln!(f, "Reference contigs absent from splice index")?;
                writeln!(f, "------------------------------------------")?;
                for (contig, value) in missing_contigs {
                    writeln!(
                        f,
                        "  {:<24} {}",
                        contig,
                        value.to_formatted_string(&Locale::en)
                    )?;
                }
                writeln!(f)?;
            }
        }

        // Error report (if any)
        if !self.error_counts.is_empty() {
            let total = if self.total > 0 {
                self.total
            } else {
                self.get_issue_count("reads_processed")
                    .max(self.get_issue_count("bam_records_seen"))
                    .max(1)
            };
            writeln!(
                f,
                "Reported issues (n={})",
                total.to_formatted_string(&Locale::en)
            )?;
            writeln!(
                f,
                "  {:<32} {:<15} {}",
                "Error Type", "Count", "Fraction total [%]"
            )?;
            writeln!(f, "  {}", "-".repeat(32 + 1 + 15 + 19))?;
            // stable order: sort by key
            let mut keys: Vec<_> = self.error_counts.keys().collect();
            keys.sort();
            for k in keys {
                let c = self.error_counts.get(k).copied().unwrap_or(0);
                writeln!(
                    f,
                    "  {:<32} {:<15} {:.2}",
                    k,
                    c.to_formatted_string(&Locale::en),
                    RunStats::pct(c, total),
                )?;
            }
            writeln!(f)?;
        }

        // Named signed diagnostic histograms.
        for (name, hist) in &self.signed_histograms {
            if hist.is_empty() {
                continue;
            }
            writeln!(f, "Histogram: {name}")?;
            if hist.underflow > 0 {
                writeln!(
                    f,
                    "  < {:>4}: {}",
                    hist.min,
                    hist.underflow.to_formatted_string(&Locale::en)
                )?;
            }
            for (i, &count) in hist.counts.iter().enumerate() {
                if count > 0 {
                    let value = hist.min + i as i32;
                    writeln!(
                        f,
                        "  {:>6}: {}",
                        value,
                        count.to_formatted_string(&Locale::en)
                    )?;
                }
            }
            if hist.overflow > 0 {
                writeln!(
                    f,
                    "  > {:>4}: {}",
                    hist.max,
                    hist.overflow.to_formatted_string(&Locale::en)
                )?;
            }
            writeln!(f)?;
        }

        // Histogram (only show if anything non-zero)
        if self.hist.iter().any(|&x| x != 0) {
            writeln!(f, "Histogram")?;
            for (i, &v) in self.hist.iter().enumerate() {
                if v != 0 {
                    writeln!(f, "  bin {:>2}: {}", i, v.to_formatted_string(&Locale::en))?;
                }
            }
            writeln!(f)?;
        }

        // Timings
        writeln!(f, "Timings")?;
        writeln!(
            f,
            "  overall     : {}",
            RunStats::dur_str(self.absolute_start.elapsed().unwrap_or(Duration::new(0, 0)))
        )?;
        writeln!(f, "  file I/O    : {}", RunStats::dur_str(self.file_io_time))?;
        writeln!(f, "  single-cpu  : {}", RunStats::dur_str(self.single_processor_time))?;
        writeln!(f, "  multi-cpu   : {}", RunStats::dur_str(self.multi_processor_time))?;
        if self.subprocess_time != Duration::new(0, 0) {
            writeln!(f, "  subprocess  : {}", RunStats::dur_str(self.subprocess_time))?;
        }

        if !self.named_timings.is_empty() {
            writeln!(f)?;
            writeln!(f, "Named timings")?;

            let mut names: Vec<_> = self.named_timings.keys().collect();
            names.sort();

            for name in names {
                if let Some(duration) = self.named_timings.get(name) {
                    writeln!(f, "  {:<32} {}", format!("{name}:"), RunStats::dur_str(*duration))?;
                }
            }
        }

        Ok(())
    }
}

impl RunStats {
    pub fn new(log_writer: Option<File>, min_quality: f32, max_reads: usize) -> Self {
        let absolute_start = SystemTime::now();
        let single_processor_time = Duration::new(0, 0);
        let multi_processor_time = Duration::new(0, 0);
        let file_io_time = Duration::new(0, 0);
        let reads_log = BTreeMap::new();
        let subprocess_time = Duration::new(0, 0);
        let mut this = Self {
            quality: 0,
            length: 0,
            analyzed: 1,
            n_s: 0,
            poly_a: 0,
            no_sample: 0,
            no_data: 0,
            ok_reads: 0,
            cellular_reads: 0,
            multimapper: 0,
            pcr_duplicates: 0,
            split: 1_000_000,
            log_iter: 0,
            log_writer,
            min_quality,
            max_reads,
            local_dup: 0,
            total: 0,
            absolute_start,
            realtive_start: None,
            tmp_counter: None,
            single_processor_time,
            multi_processor_time,
            file_io_time,
            subprocess_time,
            named_timer_starts: HashMap::new(),
            named_timings: HashMap::new(),
            reads_log,
            error_counts: HashMap::new(), // Initialize the HashMap
            signed_histograms: BTreeMap::new(),
            std_out_is_tty: is(atty::Stream::Stdout),
            hist: vec![0; 20],
        };
        this.start_counter();
        this
    }

    /// Start or restart a named wall-clock timer.
    ///
    /// Named timers are independent from `start_counter()` and the legacy
    /// file-I/O / single-CPU / multi-CPU / subprocess buckets. Multiple named
    /// timers may therefore overlap. Starting an already-running timer resets
    /// that timer's start point without changing its accumulated duration.
    pub fn start_timer(&mut self, name: impl Into<String>) {
        self.named_timer_starts
            .insert(name.into(), SystemTime::now());
    }

    /// Stop a named timer and add the elapsed wall-clock time to its accumulator.
    ///
    /// Returns the elapsed duration for this timer interval. If the timer was not
    /// running, returns `None` and leaves the accumulated timing unchanged.
    pub fn stop_timer(&mut self, name: &str) -> Option<Duration> {
        let start = self.named_timer_starts.remove(name)?;
        let elapsed = start.elapsed().unwrap_or(Duration::ZERO);
        *self
            .named_timings
            .entry(name.to_string())
            .or_insert(Duration::ZERO) += elapsed;
        Some(elapsed)
    }

    /// Add an externally measured duration to a named timer.
    pub fn add_timer_duration(&mut self, name: impl Into<String>, duration: Duration) {
        *self
            .named_timings
            .entry(name.into())
            .or_insert(Duration::ZERO) += duration;
    }

    /// Accumulated duration for a named timer. Running time that has not yet been
    /// stopped is intentionally not included.
    pub fn timer_duration(&self, name: &str) -> Duration {
        self.named_timings
            .get(name)
            .copied()
            .unwrap_or(Duration::ZERO)
    }

    /// Whether a named timer currently has an active interval.
    pub fn timer_is_running(&self, name: &str) -> bool {
        self.named_timer_starts.contains_key(name)
    }

    pub fn iterate_hist(&mut self, id: usize) {
        if id < self.hist.len() {
            self.hist[id] += 1;
        }
    }

    /// Observe one signed integer value in a bounded named histogram.
    /// The first observation fixes the inclusive range for that histogram.
    pub fn observe_signed_histogram(&mut self, name: &str, value: i32, min: i32, max: i32) {
        let hist = self
            .signed_histograms
            .entry(name.to_string())
            .or_insert_with(|| SignedHistogram::new(min, max));
        assert_eq!(
            (hist.min, hist.max),
            (min, max),
            "histogram '{name}' reused with a different range"
        );
        hist.observe(value);
    }

    pub fn start_counter(&mut self) {
        self.realtive_start = Some(SystemTime::now());
    }

    pub fn start_ticker(&mut self) {
        self.tmp_counter = Some(SystemTime::now());
    }
    pub fn stop_ticker(&mut self) -> (u128, u128, u128, u128) {
        let ret = RunStats::split_duration(
            self.tmp_counter
                .unwrap_or(SystemTime::now())
                .elapsed()
                .unwrap(),
        );
        self.tmp_counter = Some(SystemTime::now());
        ret
    }

    pub fn stop_single_processor_time(&mut self) {
        self.single_processor_time += self.realtive_start.unwrap().elapsed().unwrap();
        self.start_counter();
    }

    pub fn stop_multi_processor_time(&mut self) {
        self.multi_processor_time += self.realtive_start.unwrap().elapsed().unwrap();
        self.start_counter();
    }

    pub fn subprocess_time(&mut self) {
        self.subprocess_time += self.realtive_start.unwrap().elapsed().unwrap();
        self.start_counter();
    }

    pub fn stop_file_io_time(&mut self) {
        self.file_io_time += self.realtive_start.unwrap().elapsed().unwrap();
        self.start_counter();
    }

    pub fn elapsed_time_split(&self) -> (u128, u128, u128, u128) {
        let elapsed = self.absolute_start.elapsed().unwrap();
        RunStats::split_duration(elapsed)
    }

    pub fn now(&self) -> String {
        let now: DateTime<Utc> = Utc::now();
        format!("{}", now)
    }

    // Unified reporting method that logs errors into the HashMap
    pub fn report_error(&mut self, issue: impl Into<String>) {
        *self.error_counts.entry(issue.into()).or_insert(0) += 1;
    }

    // Unified reporting method that logs errors into the HashMap
    pub fn report(&mut self, info: impl Into<String>) {
        self.report_n(info, 1);
    }

    /// Add `count` observations to a named report counter. This is useful for
    /// batched/parallel code that already knows the multiplicity and should not
    /// loop merely to update RunStats.
    pub fn report_n(&mut self, info: impl Into<String>, count: usize) {
        *self.reads_log.entry(info.into()).or_insert(0) += count;
    }

    // Optionally, add a method to retrieve counts for a specific issue
    pub fn get_issue_count(&self, issue: &str) -> usize {
        self.reads_log
            .get(issue)
            .or_else(|| self.error_counts.get(issue))
            .copied()
            .unwrap_or(0)
    }

    // Method to export error_counts to a CSV file
    pub fn report_to_csv(&self, file_path: &str) {
        let mut file = File::create(file_path).unwrap(); // Create a file for writing
        writeln!(file, "Report Type\tCount").unwrap(); // Write CSV header

        // Iterate over the error_counts and write each as a row in the CSV
        for (error_type, count) in &self.error_counts {
            match writeln!(file, "{}\t{}", error_type, count) {
                Ok(_) => {}
                Err(err) => {
                    eprintln!("An error occured while exporting the mapping report:\n{err}")
                }
            }; // Write each error type and count
        }

        //Ok(())  // Return Ok if successful
    }

    // Method to export error_counts to a CSV-formatted String
    pub fn report_to_string(&self) -> String {
        // Start with the header
        let mut output = String::from("Error Type\tCount\n");

        // Iterate over the error_counts and append each as a row in the CSV format
        for (error_type, count) in &self.error_counts {
            // Append each error type and count, followed by a newline
            let formatted = count.to_formatted_string(&Locale::en);
            output.push_str(&format!("{}\t{}\n", error_type, formatted));
        }

        output // Return the content as a String
    }

    pub fn split_duration(elapsed: Duration) -> (u128, u128, u128, u128) {
        let mut milli = elapsed.as_millis();

        let mil = milli % 1000;
        milli = (milli - mil) / 1000;

        let sec = milli % 60;
        milli = (milli - sec) / 60;

        let min = milli % 60;
        milli = (milli - min) / 60;

        (milli, min, sec, mil)
    }

    pub fn iter_read_type(&mut self, name: &str) {
        *self.reads_log.entry(name.to_string()).or_insert(0) += 1;
    }

    pub fn read_types_to_string(&self, names: Vec<&str>) -> String {
        let mut formatted_entries = String::new();

        for name in &names {
            let value = self.reads_log.get(*name).unwrap_or(&0);
            let formatted_name = format!("{:<18}:", name);
            formatted_entries.push_str(&format!(
                "{} {} reads ({:.2}% of cellular)\n",
                formatted_name,
                value,
                *value as f32 / self.cellular_reads as f32 * 100_f32
            ));
        }
        formatted_entries
    }

    pub fn merge(&mut self, other: &RunStats) {
        self.no_sample += other.no_sample;
        self.no_data += other.no_data;
        //unknown is defined without multiprocessor support
        self.ok_reads += other.ok_reads;
        self.pcr_duplicates += other.pcr_duplicates;
        self.cellular_reads += other.cellular_reads;
        for (name, value) in &other.reads_log {
            *self.reads_log.entry(name.to_string()).or_insert(0) += value;
        }
        self.analyzed = self.total;
        for (error_type, count) in &other.error_counts {
            // For each error type in `other`, increment the value in `self`
            *self.error_counts.entry(error_type.clone()).or_insert(0) += count;
        }
        for (a, b) in self.hist.iter_mut().zip(&other.hist) {
            *a += *b;
        }
        for (name, other_hist) in &other.signed_histograms {
            match self.signed_histograms.get_mut(name) {
                Some(hist) => hist.merge(other_hist),
                None => {
                    self.signed_histograms
                        .insert(name.clone(), other_hist.clone());
                }
            }
        }
        for (name, duration) in &other.named_timings {
            *self
                .named_timings
                .entry(name.clone())
                .or_insert(Duration::ZERO) += *duration;
        }
    }

    pub fn write_to_log(&mut self, text: String) {
        match &mut self.log_writer {
            Some(file) => {
                match writeln!(file, "{text}") {
                    Ok(_) => (),
                    Err(err) => {
                        eprintln!("write error: {err}");
                    }
                };
            }
            None => {}
        }
    }

    /// add info from .report() into the log file as tab sep tables.
    pub fn log_report(&mut self) {
        let log_str = self.report_to_string();
        self.write_to_log(log_str);
    }

    pub fn log(&mut self, pb: &ProgressBar) {
        if self.total % self.split == 0 {
            self.log_iter += 1;
            let log_str = self.log_str();
            pb.set_message(log_str.clone());
            pb.inc(1);
            self.write_to_log(log_str);
            self.local_dup = 0;
        }
    }

    pub fn log_str(&mut self) -> String {
        format!(
            "{:.2} mio reads ({:.2}% with cell_id, {:.2}% with gene_id {:.2}% multimapper)",
            self.total as f32 / self.split as f32,
            self.cellular_reads as f32 / (self.analyzed) as f32 * 100.0,
            self.ok_reads as f32 / (self.analyzed) as f32 * 100.0,
            self.multimapper as f32 / (self.analyzed) as f32 * 100.0,
        )
    }
    pub fn program_states_string(&self) -> String {
        let mut result = String::from("");
        let (mut hours, mut min, mut sec, mut mulli) =
            Self::split_duration(self.absolute_start.elapsed().unwrap());
        result += format!(
            "   overall run time {} h {} min {} sec {} millisec\n",
            hours, min, sec, mulli
        )
        .as_str();
        (hours, min, sec, mulli) = Self::split_duration(self.file_io_time);
        result += format!(
            "   file-io run time {} h {} min {} sec {} millisec\n",
            hours, min, sec, mulli
        )
        .as_str();
        (hours, min, sec, mulli) = Self::split_duration(self.single_processor_time);
        result += format!(
            "single-cpu run time {} h {} min {} sec {} millisec\n",
            hours, min, sec, mulli
        )
        .as_str();
        (hours, min, sec, mulli) = Self::split_duration(self.multi_processor_time);
        result += format!(
            " multi-cpu run time {} h {} min {} sec {} millisec\n",
            hours, min, sec, mulli
        )
        .as_str();
        if self.subprocess_time != Duration::new(0, 0) {
            (hours, min, sec, mulli) = Self::split_duration(self.subprocess_time);
            result += format!(
                "subprocess run time {} h {} min {} sec {} millisec\n",
                hours, min, sec, mulli
            )
            .as_str();
        }
        result
    }

    pub fn summary(&mut self, reads_genes: usize, reads_ab: usize, reads_samples: usize) -> String {
        let pcr_duplicates = self.cellular_reads - reads_genes - reads_ab - reads_samples;

        let unknown = self.quality + self.length + self.n_s + self.poly_a;
        let mut result = "\nSummary:\n".to_owned()
	    	+format!(     "cellular   reads  : {} reads ({:.2}% of total)\n", self.cellular_reads, (self.cellular_reads as f32 / self.total as f32) * 100.0 ).as_str()
	    	+format!(     "no cell ID reads  : {} reads ({:.2}% of total)\n", self.no_sample, (self.no_sample as f32 / self.total as f32) * 100.0).as_str()
	    	+format!(     "no gene ID reads  : {} reads ({:.2}% of total)\n", self.no_data.saturating_sub(self.no_sample), ( self.no_data.saturating_sub( self.no_sample) as f32 / self.total as f32) * 100.0).as_str()
	    	+format!(     "filtered   reads  : {} reads ({:.2}% of total)\n", unknown, (unknown as f32 / self.total as f32) * 100.0).as_str()
	    	+format!(     " ->  multimapper  : {} reads ({:.2}% of total)\n", self.multimapper, ( self.multimapper as f32 / self.total as f32) * 100.0).as_str()
	    	+format!(     " -> bad qualiity  : {} reads ({:.2}% of total)\n", self.quality, ( self.quality as f32 / self.total as f32) * 100.0).as_str()
	    	+format!(     " ->    too short  : {} reads ({:.2}% of total)\n", self.length, ( self.length as f32 / self.total as f32) * 100.0).as_str()
	    	+format!(     " ->          N's  : {} reads ({:.2}% of total)\n", self.n_s, ( self.n_s as f32 / self.total as f32) * 100.0).as_str()
	    	+"\n"
	    	+format!(     "total      reads  : {} reads\n", self.total ).as_str()
	    	+"\ncollected read counts:\n"
	    	+self.read_types_to_string(vec!["expression reads", "antibody reads", "sample reads"]).as_str()
	    	+"\nreported UMI counts:\n"
	    	+format!(     "expression reads  : {} UMIs ({:.2}% of cellular)\n", reads_genes, (reads_genes as f32 / self.cellular_reads as f32) * 100.0 ).as_str()
	    	+format!(     "antibody reads    : {} UMIs ({:.2}% of cellular)\n", reads_ab, (reads_ab as f32 / self.cellular_reads as f32) * 100.0 ).as_str()
	    	+format!(     "sample reads      : {} UMIs ({:.2}% of cellular)\n", reads_samples, (reads_samples as f32 / self.cellular_reads as f32) * 100.0 ).as_str()
	    	//+format!(     "unique reads      : {} reads ({:.2}% of cellular)\n", reads_genes + reads_ab + reads_samples, ( (reads_genes + reads_ab + reads_samples) as f32 / self.cellular_reads as f32) * 100.0 ).as_str()
	    	+format!(     "\nPCR duplicates or bad cells: {} reads ({:.2}% of cellular)\n\n", pcr_duplicates, ( pcr_duplicates as f32 / self.cellular_reads as f32 ) * 100.0 ).as_str()
	   		+"timings:\n";
        result += &self.program_states_string();
        self.write_to_log(result.clone());
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{Duration, SystemTime};

    fn base(mi_total: usize) -> RunStats {
        // Build a RunStats that is deterministic enough for string assertions
        // (absolute_start is set in the past so overall elapsed is non-zero).
        let mut m = RunStats::new(None, 0.0, 0);
        m.total = mi_total;

        // Make timings deterministic-ish (overall is variable; we won't assert its value)
        m.absolute_start = SystemTime::now() - Duration::from_millis(25);
        m.file_io_time = Duration::from_millis(10);
        m.single_processor_time = Duration::from_millis(20);
        m.multi_processor_time = Duration::from_millis(30);
        m.subprocess_time = Duration::new(0, 0);

        // Keep analyzed stable for % of analyzed lines in Counts
        m.analyzed = if mi_total == 0 { 0 } else { mi_total };

        m
    }

    #[test]
    fn run_stats_display_full_layout_smoke_prints_every_section() {
        let mut mi = RunStats::new(None, 0.9, 10_000_000);

        // Make totals non-zero so "Counts" is printed
        mi.total = 1_234_567;
        mi.analyzed = mi.total;

        // Fill counters so all count-lines show something meaningful
        mi.cellular_reads = 900_000;
        mi.ok_reads = 850_000;
        mi.no_sample = 12_345;
        mi.no_data = 23_456;
        mi.multimapper = 7_890;
        mi.pcr_duplicates = 54_321;

        // Unknown filters (quality + length + n_s + poly_a)
        mi.quality = 111;
        mi.length = 222;
        mi.n_s = 333;
        mi.poly_a = 444;

        // Timings: make them non-zero and stable-ish
        mi.absolute_start = SystemTime::now() - Duration::from_millis(25);
        mi.file_io_time = Duration::from_millis(10);
        mi.single_processor_time = Duration::from_millis(20);
        mi.multi_processor_time = Duration::from_millis(30);
        mi.subprocess_time = Duration::from_millis(12); // ensure subprocess line appears

        // Read types section (non-empty reads_log)
        mi.iter_read_type("expression reads");
        mi.iter_read_type("expression reads");
        mi.iter_read_type("antibody reads");
        mi.iter_read_type("sample reads");

        // Reported issues section (non-empty error_counts; also checks stable sorted printing)
        mi.report_error("zzz");
        mi.report_error("aaa");
        mi.report_error("aaa");

        // Histogram section: only non-zero bins should print
        mi.hist.iter_mut().for_each(|x| *x = 0);
        mi.hist[1] = 2;
        mi.hist[3] = 5;

        let rendered = format!("{mi}");

        // Print full layout for debugging / inspection
        // Run with: cargo test -- --nocapture
        println!("{rendered}");

        // ----- sections exist -----
        assert!(rendered.contains("RunStats\n"));
        assert!(rendered.contains("  started: "));
        assert!(rendered.contains("\nCounts\n"));
        assert!(rendered.contains("\nRead types (n=1,234,567)\n"));
        assert!(rendered.contains("\nReported issues (n=1,234,567)\n"));
        assert!(rendered.contains("\nHistogram\n"));
        assert!(rendered.contains("\nTimings\n"));
        assert!(rendered.contains("  subprocess  : ")); // because subprocess_time != 0

        // ----- a few key count lines (not too strict) -----
        assert!(rendered.contains("  total reads        : 1,234,567"));
        assert!(rendered.contains("  cellular reads     : 900,000"));
        assert!(rendered.contains("  ok reads           : 850,000"));
        assert!(rendered.contains("  no cell id         : 12,345"));
        assert!(rendered.contains("  no gene id         : 23,456"));
        assert!(rendered.contains("  multimapper        : 7,890"));
        assert!(rendered.contains("  pcr duplicates     : 54,321"));

        // unknown breakdown should show sum 111+222+333+444 = 1,110
        assert!(rendered.contains("  filtered (unknown) : 1,110"));
        assert!(rendered.contains("    -> bad quality   : 111"));
        assert!(rendered.contains("    -> too short     : 222"));
        assert!(rendered.contains("    -> N's           : 333"));
        assert!(rendered.contains("    -> polyA         : 444"));

        // ----- Read types contain names -----
        assert!(rendered.contains("expression reads:"));
        assert!(rendered.contains("antibody reads:"));
        assert!(rendered.contains("sample reads:"));

        // ----- Reported issues are sorted by key: aaa before zzz -----
        let pos_aaa = rendered.find("\n  aaa").expect("missing 'aaa' row");
        let pos_zzz = rendered.find("\n  zzz").expect("missing 'zzz' row");
        assert!(pos_aaa < pos_zzz, "error keys should be printed sorted");

        // ----- Histogram prints only non-zero bins -----
        assert!(rendered.contains("  bin  1: 2"));
        assert!(rendered.contains("  bin  3: 5"));
        assert!(!rendered.contains("  bin  0: "));
        assert!(!rendered.contains("  bin  2: "));
    }
    #[test]
    fn counts_section_requires_total_and_meaningful_core_counts() {
        let mut m0 = base(0);
        // Even if legacy counters are populated, total==0 means no Counts block.
        m0.ok_reads = 10;
        m0.cellular_reads = 10;
        let s0 = format!("{m0}");
        assert!(!s0.contains("\nCounts\n"));

        // A known total alone is not enough: tools that only populate reads_log
        // or named counters must not emit a misleading all-zero legacy summary.
        let m1 = base(1);
        let s1 = format!("{m1}");
        assert!(!s1.contains("\nCounts\n"));

        let mut m2 = base(1);
        m2.ok_reads = 1;
        let s2 = format!("{m2}");
        assert!(s2.contains("\nCounts\n"));
    }

    #[test]
    fn read_type_fractions_use_reads_processed_counter_as_denominator() {
        let mut mi = RunStats::new(None, 0.0, 0);
        mi.report_n("reads_processed", 1_000);
        mi.report_n("unique_genomic", 250);
        mi.report_n("duplicate", 100);

        let rendered = format!("{mi}");

        assert!(rendered.contains("Read types (n=1,000)"));
        assert!(rendered.contains("reads_processed:"));
        assert!(rendered.contains("100.00"));
        assert!(rendered.contains("unique_genomic:"));
        assert!(rendered.contains("25.00"));
        assert!(rendered.contains("duplicate:"));
        assert!(rendered.contains("10.00"));
    }

    #[test]
    fn read_type_fractions_use_bam_records_seen_when_no_fastq_total_exists() {
        let mut mi = RunStats::new(None, 0.0, 0);
        mi.report_n("bam_records_seen", 2_000);
        mi.report_n("unmapped", 500);

        let rendered = format!("{mi}");

        assert!(rendered.contains("Read types (n=2,000)"));
        assert!(rendered.contains("bam_records_seen:"));
        assert!(rendered.contains("unmapped:"));
        assert!(rendered.contains("25.00"));
    }

    #[test]
    fn named_timers_accumulate_and_are_independent() {
        let mut mi = RunStats::new(None, 0.0, 0);

        mi.start_timer("read_fastq");
        std::thread::sleep(Duration::from_millis(2));
        let first = mi
            .stop_timer("read_fastq")
            .expect("timer should be running");
        assert!(first >= Duration::from_millis(1));

        mi.start_timer("read_fastq");
        mi.start_timer("collect_features");
        std::thread::sleep(Duration::from_millis(2));
        mi.stop_timer("collect_features").unwrap();
        mi.stop_timer("read_fastq").unwrap();

        assert!(mi.timer_duration("read_fastq") >= first);
        assert!(mi.timer_duration("collect_features") >= Duration::from_millis(1));
        assert!(!mi.timer_is_running("read_fastq"));
    }

    #[test]
    fn merge_accumulates_named_timings() {
        let mut left = RunStats::new(None, 0.0, 0);
        let mut right = RunStats::new(None, 0.0, 0);

        left.add_timer_duration("read_fastq", Duration::from_millis(10));
        right.add_timer_duration("read_fastq", Duration::from_millis(15));
        right.add_timer_duration("bam_collect", Duration::from_millis(7));

        left.merge(&right);

        assert_eq!(left.timer_duration("read_fastq"), Duration::from_millis(25));
        assert_eq!(left.timer_duration("bam_collect"), Duration::from_millis(7));
    }

    #[test]
    fn display_prints_named_timings_in_stable_order() {
        let mut mi = RunStats::new(None, 0.0, 0);
        mi.add_timer_duration("write_star", Duration::from_millis(3));
        mi.add_timer_duration("read_fastq", Duration::from_millis(5));

        let rendered = format!("{mi}");
        assert!(rendered.contains("Named timings"));

        let read = rendered.find("read_fastq:").unwrap();
        let write = rendered.find("write_star:").unwrap();
        assert!(read < write);
    }

    #[test]
    fn signed_histogram_is_bounded_and_merges() {
        let mut a = RunStats::new(None, 0.0, 0);
        a.observe_signed_histogram("splice donor offset [bp]", -1, -2, 2);
        a.observe_signed_histogram("splice donor offset [bp]", 9, -2, 2);

        let mut b = RunStats::new(None, 0.0, 0);
        b.observe_signed_histogram("splice donor offset [bp]", -1, -2, 2);
        b.observe_signed_histogram("splice donor offset [bp]", -9, -2, 2);
        a.merge(&b);

        let hist = a.signed_histograms.get("splice donor offset [bp]").unwrap();
        assert_eq!(hist.counts[1], 2); // -1
        assert_eq!(hist.underflow, 1);
        assert_eq!(hist.overflow, 1);
    }
}

impl RunStats {
fn dur_str(d: Duration) -> String {
    let (h, m, s, ms) = RunStats::split_duration(d);
    format!("{h} h {m} min {s} sec {ms} ms")
}
}

impl RunStats {
fn pct(n: usize, d: usize) -> f32 {
    if d == 0 {
        0.0
    } else {
        (n as f32 / d as f32) * 100.0
    }
}
}
