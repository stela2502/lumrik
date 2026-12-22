use int_to_dna::IntToDna;

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("int_to_string --from <utf8|int|base85> --to <utf8|int|base85> <value> [--length <bases>]\nInteger input requires --length or a length:value prefix; integer output includes that prefix.");
        return Ok(());
    }
    let mut from = None;
    let mut to = None;
    let mut length = None;
    let mut value = None;
    let mut iter = args.iter();
    while let Some(arg) = iter.next() {
        match arg.as_str() {
            "--from" => from = iter.next().map(String::as_str),
            "--to" | "to" => to = iter.next().map(String::as_str),
            "--length" => length = Some(iter.next().ok_or("missing length")?.parse::<usize>().map_err(|_| "invalid length")?),
            _ if value.is_none() => value = Some(arg.as_str()),
            _ => return Err(format!("unexpected argument: {arg}")),
        }
    }
    let value = value.ok_or("missing input value")?;
    let dna = match from {
        Some("utf8" | "dna") => {
            if !value.bytes().all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')) {
                return Err("lossless two-bit encoding requires A/C/G/T".into());
            }
            IntToDna::try_new(value)?
        }
        Some("base85") => IntToDna::from_base85(value)?,
        Some("int") => {
            let (n, v) = match value.split_once(':') {
                Some((n, v)) => (n.parse::<usize>().map_err(|_| "invalid length")?, v),
                None => (length.ok_or("integer input requires --length")?, value),
            };
            IntToDna::from_sized_u128(v.parse().map_err(|_| "invalid u128")?, n)?
        }
        _ => return Err("expected --from utf8|int|base85".into()),
    };
    match to {
        Some("utf8" | "dna") => println!("{}", dna.to_string(dna.size)),
        Some("base85") => println!("{}", dna.to_base85()),
        Some("int") if dna.size <= 64 => println!("{}:{}", dna.size, dna.into_u128()),
        Some("int") => return Err("integer output supports at most 64 bases".into()),
        _ => return Err("expected --to utf8|int|base85".into()),
    }
    Ok(())
}
