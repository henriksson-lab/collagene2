//! One bounded JSON syntax admission, including duplicate members in unmapped data.
use collagene_model::Error;
use serde::de::{DeserializeSeed, Error as _, MapAccess, SeqAccess, Visitor};
use serde_json::{Map, Number, Value};
use std::fmt;

const MAX_NODES: usize = 100_000;
const MAX_DEPTH: usize = 32;
struct Ledger {
    nodes: usize,
    text: usize,
    refused: bool,
}
struct Seed<'a> {
    ledger: &'a mut Ledger,
    depth: usize,
}
impl<'de> DeserializeSeed<'de> for Seed<'_> {
    type Value = Value;
    fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> Result<Value, D::Error> {
        self.ledger.nodes += 1;
        if self.ledger.nodes > MAX_NODES || self.depth > MAX_DEPTH {
            self.ledger.refused = true;
            return Err(D::Error::custom("Benchling JSON node/depth admission"));
        }
        d.deserialize_any(self)
    }
}
impl Seed<'_> {
    fn text<E: serde::de::Error>(&mut self, text: &str) -> Result<(), E> {
        self.ledger.text = self
            .ledger
            .text
            .checked_add(text.len())
            .filter(|n| *n <= super::MAX_SOURCE_BYTES)
            .ok_or_else(|| {
                self.ledger.refused = true;
                E::custom("Benchling JSON text admission")
            })?;
        Ok(())
    }
}
impl<'de> Visitor<'de> for Seed<'_> {
    type Value = Value;
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str("bounded Benchling JSON")
    }
    fn visit_bool<E: serde::de::Error>(self, v: bool) -> Result<Value, E> {
        Ok(Value::Bool(v))
    }
    fn visit_i64<E: serde::de::Error>(self, v: i64) -> Result<Value, E> {
        Ok(Value::Number(v.into()))
    }
    fn visit_u64<E: serde::de::Error>(self, v: u64) -> Result<Value, E> {
        Ok(Value::Number(v.into()))
    }
    fn visit_f64<E: serde::de::Error>(self, v: f64) -> Result<Value, E> {
        Number::from_f64(v)
            .map(Value::Number)
            .ok_or_else(|| E::custom("nonfinite JSON number"))
    }
    fn visit_unit<E: serde::de::Error>(self) -> Result<Value, E> {
        Ok(Value::Null)
    }
    fn visit_none<E: serde::de::Error>(self) -> Result<Value, E> {
        Ok(Value::Null)
    }
    fn visit_str<E: serde::de::Error>(mut self, v: &str) -> Result<Value, E> {
        self.text(v)?;
        Ok(Value::String(v.to_owned()))
    }
    fn visit_string<E: serde::de::Error>(mut self, v: String) -> Result<Value, E> {
        self.text(&v)?;
        Ok(Value::String(v))
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut a: A) -> Result<Value, A::Error> {
        let mut values = Vec::new();
        while let Some(value) = a.next_element_seed(Seed {
            ledger: &mut *self.ledger,
            depth: self.depth + 1,
        })? {
            values.push(value);
        }
        Ok(Value::Array(values))
    }
    fn visit_map<A: MapAccess<'de>>(mut self, mut a: A) -> Result<Value, A::Error> {
        let mut values = Map::new();
        while let Some(key) = a.next_key::<String>()? {
            if key.len() > 256 || values.len() >= 4096 {
                self.ledger.refused = true;
                return Err(A::Error::custom("Benchling JSON member admission"));
            }
            if values.contains_key(&key) {
                return Err(A::Error::custom("duplicate Benchling JSON member"));
            }
            self.text(&key)?;
            let value = a.next_value_seed(Seed {
                ledger: &mut *self.ledger,
                depth: self.depth + 1,
            })?;
            values.insert(key, value);
        }
        Ok(Value::Object(values))
    }
}
pub(super) fn parse(bytes: &[u8]) -> Result<Value, Error> {
    if bytes.len() > super::MAX_SOURCE_BYTES {
        return Err(Error::TooLarge);
    }
    let mut d = serde_json::Deserializer::from_slice(bytes);
    let mut ledger = Ledger {
        nodes: 0,
        text: 0,
        refused: false,
    };
    let value = Seed {
        ledger: &mut ledger,
        depth: 0,
    }
    .deserialize(&mut d)
    .map_err(|e| {
        if ledger.refused {
            Error::TooLarge
        } else {
            super::bad(format!("invalid bounded JSON: {e}"))
        }
    })?;
    d.end()
        .map_err(|e| super::bad(format!("trailing JSON data: {e}")))?;
    Ok(value)
}
