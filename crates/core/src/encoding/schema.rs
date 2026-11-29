//! JSON Schema for explicit-null fields whose omission is rejected by serde.
//!
//! Schemars treats Option<T> as optional in a deserialize schema. Its `required`
//! validation override also strips null from that field's schema. Using this
//! function with `schema_with` preserves the actual Option<T> value schema while
//! the generated field schema is required (its helper type is not an Option).
//! This changes advertised structure only, never the current runtime DTO.
use schemars::{JsonSchema, Schema, SchemaGenerator};

pub(crate) fn required_nullable<T: JsonSchema>(generator: &mut SchemaGenerator) -> Schema {
    Option::<T>::json_schema(generator)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde::Deserialize;

    #[derive(Deserialize, JsonSchema)]
    #[serde(deny_unknown_fields)]
    struct Declaration {
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[schemars(schema_with = "required_nullable::<bool>")]
        value: Option<bool>,
    }

    #[test]
    fn explicit_null_is_required_without_removing_null_from_its_schema() {
        let schema = serde_json::to_value(schemars::schema_for!(Declaration)).unwrap();
        assert_eq!(schema["required"], serde_json::json!(["value"]));
        assert_eq!(
            schema["properties"]["value"]["type"],
            serde_json::json!(["boolean", "null"])
        );
        assert!(serde_json::from_str::<Declaration>("{}").is_err());
        assert!(
            serde_json::from_str::<Declaration>(r#"{"value":null}"#)
                .unwrap()
                .value
                .is_none()
        );
        assert_eq!(
            serde_json::from_str::<Declaration>(r#"{"value":true}"#)
                .unwrap()
                .value,
            Some(true)
        );
    }
}
