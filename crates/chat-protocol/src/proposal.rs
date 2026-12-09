//! Opaque canonical workflow attachment; decoding belongs to the native analysis owner.
use serde::{Deserialize, Serialize};

pub const MAX_WORKFLOW_BYTES: usize = 8 << 20;
pub const MAX_WORKFLOW_NAME_BYTES: usize = 128;

#[derive(Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WorkflowProposal {
    #[serde(deserialize_with = "name_text")]
    pub name: String,
    #[serde(deserialize_with = "workflow_bytes")]
    pub workflow: Vec<u8>,
}
impl std::fmt::Debug for WorkflowProposal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("WorkflowProposal")
            .field("name", &self.name)
            .field("workflow_bytes", &self.workflow.len())
            .finish()
    }
}
impl WorkflowProposal {
    pub fn validate(&self) -> Result<(), crate::Error> {
        if self.name.trim().is_empty()
            || self.name.chars().any(char::is_control)
            || self.workflow.is_empty()
        {
            return Err(crate::Error::Invalid);
        }
        if self.name.len() > MAX_WORKFLOW_NAME_BYTES || self.workflow.len() > MAX_WORKFLOW_BYTES {
            return Err(crate::Error::TooLarge);
        }
        Ok(())
    }
}
fn name_text<'de, D: serde::Deserializer<'de>>(d: D) -> Result<String, D::Error> {
    crate::bounded_text::<D, MAX_WORKFLOW_NAME_BYTES>(d)
}
fn workflow_bytes<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Vec<u8>, D::Error> {
    crate::bounded_rows::<D, u8, MAX_WORKFLOW_BYTES>(d)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Response, StreamDecoder, decode_response, encode_response, encode_stream_frame};

    fn answer(workflow: Vec<u8>) -> Response {
        Response::Answer {
            message: "A proposed workflow.".into(),
            model: "test".into(),
            tools_used: vec![],
            proposal: Some(WorkflowProposal {
                name: "Assembly".into(),
                workflow,
            }),
        }
    }

    #[test]
    fn full_workflow_attachment_round_trips_in_stream_and_response() {
        let answer = answer(vec![0xa5; MAX_WORKFLOW_BYTES]);
        let encoded = encode_response(&answer).unwrap();
        assert_eq!(decode_response(&encoded).unwrap(), answer);
        let mut frame = Vec::new();
        let mut expected = Vec::new();
        for index in 1..=crate::MAX_TOOL_CALLS as u32 {
            for stage in [crate::ToolStage::Started, crate::ToolStage::Completed] {
                let event = Response::Progress(crate::Progress::ToolCall(crate::ToolCall {
                    index,
                    name: "t".repeat(128),
                    stage,
                    details: "d".repeat(crate::MAX_TOOL_DETAIL_BYTES),
                }));
                frame.extend(encode_stream_frame(&event).unwrap());
                expected.push(event);
            }
        }
        frame.extend(encode_stream_frame(&answer).unwrap());
        expected.push(answer);
        assert!(frame.len() <= crate::MAX_STREAM_BYTES);
        let mut decoder = StreamDecoder::default();
        let mut received = Vec::new();
        for chunk in frame.chunks(64 << 10) {
            received.extend(decoder.push(chunk).unwrap());
        }
        decoder.finish().unwrap();
        assert_eq!(received, expected);
    }

    #[test]
    fn native_partial_proposal_is_bounded_and_terminal_without_model_prose() {
        let proposal = WorkflowProposal {
            name: "Assembly".into(),
            workflow: vec![0xa5; 16],
        };
        let response = Response::NativeProposal {
            proposal,
            model: "test".into(),
            tools_used: vec!["plan_construct".into()],
        };
        assert_eq!(
            decode_response(&encode_response(&response).unwrap()).unwrap(),
            response
        );
        let mut decoder = StreamDecoder::default();
        assert_eq!(
            decoder
                .push(&encode_stream_frame(&response).unwrap())
                .unwrap(),
            vec![response]
        );
        decoder.finish().unwrap();
        assert!(
            Response::NativeProposal {
                proposal: WorkflowProposal {
                    name: "Assembly".into(),
                    workflow: vec![]
                },
                model: "test".into(),
                tools_used: vec![]
            }
            .validate()
            .is_err()
        );
    }

    #[test]
    fn oversized_attachments_rejected_even_without_encoder_validation() {
        let oversized = answer(vec![0; MAX_WORKFLOW_BYTES + 1]);
        assert!(encode_response(&oversized).is_err());
        let raw = [
            crate::RESPONSE_MAGIC,
            postcard::to_allocvec(&oversized).unwrap().as_slice(),
        ]
        .concat();
        assert!(decode_response(&raw).is_err());
        assert!(answer(vec![]).validate().is_err());
    }

    #[test]
    fn previous_wire_version_rejected_and_debug_omits_dna() {
        let answer = answer(b"PRIVATE_SEQUENCE".to_vec());
        let mut encoded = encode_response(&answer).unwrap();
        encoded[crate::RESPONSE_MAGIC.len() - 1] = 10;
        assert!(matches!(
            decode_response(&encoded),
            Err(crate::Error::Version)
        ));
        let debug = format!("{answer:?}");
        assert!(debug.contains("workflow_bytes: 16"));
        assert!(!debug.contains("PRIVATE_SEQUENCE"));
        assert!(!debug.contains("80, 82, 73"));
    }
}
