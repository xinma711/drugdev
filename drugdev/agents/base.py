"""
Base agent class for drug development AI agents.
"""

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any, Callable
from datetime import datetime
import logging
import json

logger = logging.getLogger(__name__)


@dataclass
class AgentMessage:
    """Message in agent conversation."""
    role: str  # user, assistant, system
    content: str
    timestamp: datetime = field(default_factory=datetime.now)
    metadata: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "role": self.role,
            "content": self.content,
            "timestamp": self.timestamp.isoformat(),
            "metadata": self.metadata,
        }


@dataclass
class AgentTool:
    """Tool available to agent."""
    name: str
    description: str
    function: Callable
    parameters: Dict[str, Any] = field(default_factory=dict)

    def to_schema(self) -> Dict[str, Any]:
        """Convert to tool schema for LLM."""
        return {
            "name": self.name,
            "description": self.description,
            "parameters": self.parameters,
        }


class BaseAgent(ABC):
    """
    Base class for AI agents in drug development pipeline.

    Provides:
    - Conversation management
    - Tool execution
    - Memory/context management
    - Logging and tracking
    """

    def __init__(
        self,
        name: str,
        description: str,
        llm_config: Optional[Dict[str, Any]] = None
    ):
        """Initialize agent."""
        self.name = name
        self.description = description
        self.llm_config = llm_config or {}

        # Conversation history
        self.messages: List[AgentMessage] = []

        # Available tools
        self.tools: Dict[str, AgentTool] = {}

        # State
        self.state: Dict[str, Any] = {}
        self.iteration_count = 0
        self.max_iterations = 10

        # Initialize with system message
        self._init_system_message()

    def _init_system_message(self) -> None:
        """Initialize system message."""
        system_msg = AgentMessage(
            role="system",
            content=self._get_system_prompt(),
        )
        self.messages.append(system_msg)

    @abstractmethod
    def _get_system_prompt(self) -> str:
        """Get system prompt for agent. Must be implemented by subclass."""
        pass

    def add_tool(self, tool: AgentTool) -> None:
        """Register a tool for the agent."""
        self.tools[tool.name] = tool
        logger.debug(f"Agent {self.name}: Registered tool {tool.name}")

    def add_message(self, role: str, content: str, **metadata) -> None:
        """Add message to conversation."""
        msg = AgentMessage(
            role=role,
            content=content,
            metadata=metadata,
        )
        self.messages.append(msg)

    async def execute_tool(
        self,
        tool_name: str,
        **kwargs
    ) -> Any:
        """Execute a registered tool."""
        if tool_name not in self.tools:
            raise ValueError(f"Unknown tool: {tool_name}")

        tool = self.tools[tool_name]
        logger.info(f"Agent {self.name}: Executing tool {tool_name}")

        try:
            result = await tool.function(**kwargs)
            return result
        except Exception as e:
            logger.error(f"Tool execution error: {e}")
            raise

    @abstractmethod
    async def run(self, task: str, context: Optional[Dict[str, Any]] = None) -> Any:
        """Run agent on a task. Must be implemented by subclass."""
        pass

    def get_conversation_history(self) -> List[Dict[str, Any]]:
        """Get conversation history."""
        return [msg.to_dict() for msg in self.messages]

    def clear_history(self, keep_system: bool = True) -> None:
        """Clear conversation history."""
        if keep_system:
            self.messages = [m for m in self.messages if m.role == "system"]
        else:
            self.messages = []
            self._init_system_message()

    def save_state(self, path: str) -> None:
        """Save agent state to file."""
        state = {
            "name": self.name,
            "messages": self.get_conversation_history(),
            "state": self.state,
            "iteration_count": self.iteration_count,
        }
        with open(path, 'w') as f:
            json.dump(state, f, indent=2)

    def load_state(self, path: str) -> None:
        """Load agent state from file."""
        with open(path, 'r') as f:
            state = json.load(f)
        self.state = state.get("state", {})
        self.iteration_count = state.get("iteration_count", 0)
