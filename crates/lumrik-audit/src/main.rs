use std::{collections::{BTreeMap, BTreeSet}, env, fs, path::{Path, PathBuf}};
use syn::{spanned::Spanned, visit::{self, Visit}, *};

#[derive(Default)]
struct Audit {
    structs: Vec<Record>,
    functions: Vec<(String, String, Vec<String>)>,
    methods: BTreeMap<String, usize>,
    references: BTreeMap<String, usize>,
    trait_impls: BTreeSet<String>,
    reference_files: usize,
    reference_failures: usize,
    findings: BTreeSet<(String, String, String)>,
    location: String,
    depth: usize,
    files: usize,
    lines: usize,
    failures: usize,
    library_files: BTreeSet<PathBuf>,
    library_free_functions: usize,
    in_library: bool,
}
struct Record { name: String, location: String, fields: usize, inner: Option<String>, children: BTreeSet<String> }

// Count layers of workspace-owned structs, not fields or standard containers.
// Ambiguous short names are excluded rather than guessed.
impl Record {
    fn deepest_path(&self, records: &BTreeMap<String, &Record>, active: &mut BTreeSet<String>) -> Vec<String> {
        if !active.insert(self.name.clone()) { return Vec::new(); }
        let mut best = Vec::new();
        for child in &self.children {
            if let Some(record) = records.get(child) {
                let path = record.deepest_path(records, active);
                if path.len() > best.len() { best = path; }
            }
        }
        active.remove(&self.name);
        best.insert(0, self.name.clone());
        best
    }
}

#[derive(Default)]
struct FieldTypes(BTreeSet<String>);
impl<'ast> Visit<'ast> for FieldTypes {
    fn visit_type_path(&mut self, node: &'ast TypePath) {
        if let Some(segment) = node.path.segments.last() {
            self.0.insert(segment.ident.to_string());
        }
        visit::visit_type_path(self, node);
    }
}

fn ordinary_accessor(name: &str, call: &ExprMethodCall) -> bool {
    // Same-name delegation of standard queries is an interface, not a processor.
    let target = call.method.to_string();
    let query = matches!(target.as_str(), "len" | "is_empty" | "get" | "contains" | "contains_key" | "iter" | "keys" | "values" | "as_ref" | "as_slice" | "count" | "size");
    query || (call.args.is_empty() && name == target && !matches!(target.as_str(), "run" | "execute" | "process" | "finish" | "flush" | "merge" | "join" | "start" | "stop" | "reset" | "clear" | "build" | "write" | "read" | "update" | "submit"))
}

fn type_name(ty: &Type) -> Option<String> {
    match ty {
        Type::Reference(r) => type_name(&r.elem),
        Type::Path(p) => p.path.segments.last().map(|s| s.ident.to_string()),
        _ => None,
    }
}

#[derive(Default)]
struct ReferenceScan {
    counts: BTreeMap<String, usize>,
}
impl<'ast> Visit<'ast> for ReferenceScan {
    fn visit_path(&mut self, node: &'ast syn::Path) {
        for segment in &node.segments {
            *self.counts.entry(segment.ident.to_string()).or_default() += 1;
        }
        visit::visit_path(self, node);
    }
}

impl Audit {
    fn scan_references(&mut self, root: &Path) -> std::io::Result<()> {
        for entry in fs::read_dir(root)? {
            let entry = entry?;
            let path = entry.path();
            let kind = entry.file_type()?;
            if kind.is_dir() {
                if !matches!(entry.file_name().to_str(), Some("target" | ".git" | "vendor" | "lumrik-audit" | "rust-htslib")) {
                    self.scan_references(&path)?;
                }
            } else if kind.is_file() && path.extension().is_some_and(|x| x == "rs") {
                self.reference_files += 1;
                match syn::parse_file(&fs::read_to_string(&path)?) {
                    Ok(file) => {
                        let mut scan = ReferenceScan::default();
                        scan.visit_file(&file);
                        for (name, count) in scan.counts {
                            *self.references.entry(name).or_default() += count;
                        }
                    }
                    Err(e) => { self.reference_failures += 1; eprintln!("reference scan {}: {e}", path.display()); }
                }
            }
        }
        Ok(())
    }

    fn at(&self, span: proc_macro2::Span) -> String {
        format!("{}:{}", self.location, span.start().line)
    }
    fn flag(&mut self, kind: &str, location: String, detail: String) {
        self.findings.insert((kind.into(), location, detail));
    }
    fn test_only(attrs: &[Attribute]) -> bool {
        attrs.iter().any(|a| a.path().is_ident("test") ||
            (a.path().is_ident("cfg") && a.parse_args::<syn::Path>().is_ok_and(|p| p.is_ident("test"))))
    }
    fn library_modules(&mut self, file: &Path, module_dir: &Path) -> std::io::Result<()> {
        let file = file.canonicalize()?;
        if !self.library_files.insert(file.clone()) { return Ok(()); }
        let source = fs::read_to_string(&file)?;
        if let Ok(parsed) = syn::parse_file(&source) {
            self.library_items(&parsed.items, file.parent().unwrap_or(module_dir), module_dir)?;
        }
        Ok(())
    }
    fn library_items(&mut self, items: &[Item], file_dir: &Path, module_dir: &Path) -> std::io::Result<()> {
        for item in items {
            match item {
                Item::Mod(m) if !Self::test_only(&m.attrs) => {
                    let name = m.ident.to_string();
                    if let Some((_, items)) = &m.content {
                        self.library_items(items, file_dir, &module_dir.join(&name))?;
                    } else {
                        let explicit = m.attrs.iter().find_map(|a| {
                            if !a.path().is_ident("path") { return None; }
                            if let Meta::NameValue(v) = &a.meta {
                                if let Expr::Lit(e) = &v.value {
                                    if let Lit::Str(s) = &e.lit { return Some(file_dir.join(s.value())); }
                                }
                            }
                            None
                        });
                        let flat = module_dir.join(format!("{name}.rs"));
                        let nested = module_dir.join(&name).join("mod.rs");
                        let path = explicit.clone().unwrap_or_else(|| if flat.is_file() { flat } else { nested });
                        if path.is_file() {
                            let child_dir = if explicit.is_some() || path.file_name().is_some_and(|n| n == "mod.rs") {
                                path.parent().unwrap().to_path_buf()
                            } else { module_dir.join(&name) };
                            self.library_modules(&path, &child_dir)?;
                        }
                    }
                }
                Item::Macro(m) if m.mac.path.is_ident("include") && !Self::test_only(&m.attrs) => {
                    if let Ok(path) = syn::parse2::<LitStr>(m.mac.tokens.clone()) {
                        let path = file_dir.join(path.value());
                        if path.is_file() { self.library_modules(&path, module_dir)?; }
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }
    fn scan(&mut self, root: &Path) -> std::io::Result<()> {
        let mut entries = fs::read_dir(root)?.collect::<std::io::Result<Vec<_>>>()?;
        entries.sort_by_key(|e| e.path());
        for entry in entries {
            let path = entry.path();
            let kind = entry.file_type()?;
            if kind.is_dir() {
                if !matches!(entry.file_name().to_str(), Some("target" | ".git" | "vendor" | "tests" | "examples" | "benches" | "lumrik-audit" | "rust-htslib")) {
                    self.scan(&path)?;
                }
            } else if kind.is_file() && path.extension().is_some_and(|x| x == "rs") {
                self.location = path.display().to_string();
                self.in_library = self.library_files.contains(&path.canonicalize()?);
                let source = fs::read_to_string(&path)?;
                self.files += 1;
                self.lines += source.lines().count();
                match syn::parse_file(&source) {
                    Ok(file) => self.visit_file(&file),
                    Err(e) => { self.failures += 1; eprintln!("{}: {e}", path.display()); }
                }
            }
        }
        Ok(())
    }
    fn finish(&mut self) {
        let names: BTreeSet<_> = self.structs.iter().map(|s| s.name.clone()).collect();
        let mut findings = Vec::new();
        let mut counts = BTreeMap::new();
        for s in &self.structs { *counts.entry(s.name.clone()).or_insert(0usize) += 1; }
        let records: BTreeMap<_, _> = self.structs.iter().filter(|s| counts[&s.name] == 1).map(|s| (s.name.clone(), s)).collect();
        for s in &self.structs {
            let methods = self.methods.get(&s.name).copied().unwrap_or(0);
            let refs = self.references.get(&s.name).copied().unwrap_or(0);
            if counts[&s.name] == 1 {
                let path = s.deepest_path(&records, &mut BTreeSet::new());
                if path.len() >= 3 {
                    findings.push(("nested-data", s.location.clone(), format!("{} struct layers: {}; review ownership, not field count", path.len(), path.join(" -> "))));
                }
            }
            if refs <= 2 { findings.push(("low-reference", s.location.clone(), format!("{}: {refs} syntactic path references; not a dead-code finding", s.name))); }
            if s.fields == 0 && methods > 0 && !self.trait_impls.contains(&s.name) {
                findings.push(("behavior-only", s.location.clone(), format!("{}: zero fields, {methods} inherent methods, no explicit trait impl found", s.name)));
            }
            if let Some(inner) = &s.inner {
                findings.push(("wrappers", s.location.clone(), format!("{} single field of type {inner}; {methods} inherent methods; review type semantics", s.name)));
            }
        }
        for (loc, name, args) in &self.functions {
            let owners: Vec<_> = args.iter().filter(|a| names.contains(*a)).collect();
            if !owners.is_empty() { findings.push(("ownership", loc.clone(), format!("{name}: candidate input owners {owners:?}; check algorithm owner and dependencies"))); }
        }
        for (kind, loc, detail) in findings { self.flag(kind, loc, detail); }
    }
}

impl<'ast> Visit<'ast> for Audit {
    fn visit_item_struct(&mut self, node: &'ast ItemStruct) {
        let name = node.ident.to_string();
        let location = self.at(node.span());
        if self.depth > 0 { self.flag("local-structs", location.clone(), name.clone()); }
        let mut children = FieldTypes::default();
        for field in &node.fields { children.visit_type(&field.ty); }
        self.structs.push(Record { children: children.0, name, location, fields: node.fields.len(), inner: if node.fields.len() == 1 { node.fields.iter().next().and_then(|f| type_name(&f.ty)) } else { None } });
        visit::visit_item_struct(self, node);
    }
    fn visit_item_mod(&mut self, node: &'ast ItemMod) {
        if !Self::test_only(&node.attrs) { visit::visit_item_mod(self, node); }
    }
    fn visit_item_fn(&mut self, node: &'ast ItemFn) {
        if Self::test_only(&node.attrs) { return; }
        if self.in_library {
            self.library_free_functions += 1;
            self.flag("library-functions", self.at(node.span()), node.sig.ident.to_string());
        }
        let args = node.sig.inputs.iter().filter_map(|a| match a { FnArg::Typed(t) => type_name(&t.ty), _ => None }).collect();
        self.functions.push((self.at(node.span()), node.sig.ident.to_string(), args));
        self.depth += 1;
        visit::visit_item_fn(self, node);
        self.depth -= 1;
    }
    fn visit_item_impl(&mut self, node: &'ast ItemImpl) {
        if node.trait_.is_some() {
            if let Some(owner) = type_name(&node.self_ty) { self.trait_impls.insert(owner); }
        } else {
            if let Some(owner) = type_name(&node.self_ty) {
                *self.methods.entry(owner.clone()).or_default() += node.items.iter().filter(|i| matches!(i, ImplItem::Fn(_))).count();
                for item in &node.items {
                    if let ImplItem::Fn(f) = item {
                        if let [Stmt::Expr(expr, _)] = f.block.stmts.as_slice() {
                            if let Expr::MethodCall(call) = expr {
                                if matches!(&*call.receiver, Expr::Field(field) if matches!(&*field.base, Expr::Path(p) if p.path.is_ident("self"))) && !ordinary_accessor(&f.sig.ident.to_string(), call) {
                                    self.flag("forwarding", self.at(f.span()), format!("{owner}::{} delegates to a field", f.sig.ident));
                                }
                            }
                        }
                    }
                }
            }
        }
        visit::visit_item_impl(self, node);
    }
    fn visit_impl_item_fn(&mut self, node: &'ast ImplItemFn) {
        self.depth += 1;
        visit::visit_impl_item_fn(self, node);
        self.depth -= 1;
    }
    fn visit_expr_if(&mut self, node: &'ast ExprIf) {
        if let Expr::Unary(u) = &*node.cond {
            if matches!(u.op, UnOp::Not(_)) {
                if let Expr::MethodCall(c) = &*u.expr {
                    if c.method == "contains" {
                        for stmt in &node.then_branch.stmts {
                            if let Stmt::Expr(Expr::MethodCall(p), _) = stmt {
                                if p.method == "push" && same_receiver(&c.receiver, &p.receiver) {
                                    self.flag("membership", self.at(node.span()), "contains followed by push on same receiver; check ordering requirements".into());
                                }
                            }
                        }
                    }
                }
            }
        }
        visit::visit_expr_if(self, node);
    }
}

fn member_eq(a: &Member, b: &Member) -> bool {
    match (a, b) {
        (Member::Named(a), Member::Named(b)) => a == b,
        (Member::Unnamed(a), Member::Unnamed(b)) => a.index == b.index,
        _ => false,
    }
}

fn same_receiver(a: &Expr, b: &Expr) -> bool {
    match (a, b) {
        (Expr::Path(a), Expr::Path(b)) => a.path.segments.iter().map(|s| &s.ident).eq(b.path.segments.iter().map(|s| &s.ident)),
        (Expr::Field(a), Expr::Field(b)) => member_eq(&a.member, &b.member) && same_receiver(&a.base, &b.base),
        _ => false,
    }
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let root = args.next().unwrap_or_else(|| ".".into());
    if root == "--help" || root == "-h" {
        println!("lumrik-audit [workspace-root] [all|library-functions|ownership|wrappers|forwarding|low-reference|behavior-only|nested-data|local-structs|membership|metrics]");
        return Ok(());
    }
    let filter = args.next().unwrap_or_else(|| "all".into());
    let filter = if filter == "unused" { eprintln!("unused is deprecated; use low-reference (not dead code)"); "low-reference".into() } else { filter };
    let filter = if filter == "data-only" { eprintln!("data-only is deprecated; use nested-data"); "nested-data".into() } else { filter };
    if !matches!(filter.as_str(), "all" | "library-functions" | "ownership" | "wrappers" | "forwarding" | "low-reference" | "behavior-only" | "nested-data" | "local-structs" | "membership" | "metrics") || args.next().is_some() { return Err("invalid arguments; see --help".into()); }
    let mut audit = Audit::default();
    let root = PathBuf::from(root);
    let crates = root.join("crates");
    let scan_root = if crates.is_dir() { &crates } else { &root };
    for entry in fs::read_dir(scan_root)? {
        let dir = entry?.path();
        if dir.file_name().is_some_and(|n| n == "rust-htslib") { continue; }
        let lib = dir.join("src/lib.rs");
        if lib.is_file() { audit.library_modules(&lib, lib.parent().unwrap())?; }
    }
    let lib = scan_root.join("src/lib.rs");
    if lib.is_file() { audit.library_modules(&lib, lib.parent().unwrap())?; }
    audit.scan(scan_root)?;
    audit.scan_references(scan_root)?;
    audit.finish();
    eprintln!("reference_files={} reference_parse_failures={}", audit.reference_files, audit.reference_failures);
    println!("category\tlocation\tdetail");
    for (kind, loc, detail) in &audit.findings {
        if filter == "all" || filter == *kind { println!("{kind}\t{loc}\t{detail}"); }
    }
    eprintln!("files={} lines={} structs={} free_functions={} inherent_methods={} findings={} parse_failures={}", audit.files, audit.lines, audit.structs.len(), audit.functions.len(), audit.methods.values().sum::<usize>(), audit.findings.len(), audit.failures);
    eprintln!("library_free_functions={}", audit.library_free_functions);
    if audit.failures > 0 || audit.reference_failures > 0 { return Err("audit incomplete: parse failures".into()); }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn distinguishes_behavior_and_trait_strategies() {
        let file = syn::parse_file("struct Processor; impl Processor { fn run() {} } struct Strategy; impl Default for Strategy { fn default() -> Self { Self } } struct Data { value: u32 }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        assert_eq!(audit.findings.iter().filter(|f| f.0 == "behavior-only").count(), 1);
        assert!(!audit.findings.iter().any(|f| f.0 == "nested-data"));
        assert!(!audit.findings.iter().any(|f| f.0 == "unused"));
    }
    #[test]
    fn references_include_test_modules() {
        let file = syn::parse_file("#[cfg(test)] mod tests { fn check() { Data::new(); } }").unwrap();
        let mut scan = ReferenceScan::default();
        scan.visit_file(&file);
        assert_eq!(scan.counts.get("Data"), Some(&1));
    }
    #[test]
    fn depth_not_width_and_cycles_terminate() {
        let file = syn::parse_file("struct Wide { a:u32,b:u32,c:u32,d:u32 } struct Leaf { n:u32 } struct Mid { leaves:Vec<Leaf> } struct Root { mid:Option<Box<Mid>> } struct Cycle { next:Option<Box<Cycle>> }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        let nested: Vec<_> = audit.findings.iter().filter(|f| f.0 == "nested-data").collect();
        assert_eq!(nested.len(), 1);
        assert!(nested[0].2.contains("Root -> Mid -> Leaf"));
    }
    #[test]
    fn forwarding_excludes_queries_but_keeps_processing() {
        let file = syn::parse_file("struct Owner { inner: Worker } impl Owner { fn len(&self)->usize { self.inner.len() } fn get(&self, i:usize) { self.inner.get(i) } fn run(&mut self) { self.inner.run() } }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        let forwards: Vec<_> = audit.findings.iter().filter(|f| f.0 == "forwarding").collect();
        assert_eq!(forwards.len(), 1);
        assert!(forwards[0].2.contains("Owner::run"));
    }
    #[test]
    fn detects_candidates() {
        let file = syn::parse_file("struct Data { values: Vec<u32> } impl Data { fn len(&self)->usize { self.values.len() } fn clear(&mut self) { self.values.clear() } } fn add(d: &mut Data, x:u32) { if !d.values.contains(&x) { d.values.push(x); } struct Local; }").unwrap();
        let mut audit = Audit::default();
        audit.visit_file(&file);
        audit.finish();
        for kind in ["ownership", "wrappers", "forwarding", "membership", "local-structs"] { assert!(audit.findings.iter().any(|f| f.0 == kind), "missing {kind}"); }
    }
}
